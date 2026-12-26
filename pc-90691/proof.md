# Parity-Odd Scalar Exclusion and Lattice Decay Bounds for the Critical 3D Ising Model (PC-90691, Block B5)

**Partial result for PC-90691 (3D Ising collection, block B5: Properties assumed by the bootstrap; proposal issue #4790).**
Pure-lattice decay bounds on $\mathbb{Z}^3$ (without any scaling-limit assumption) and explicitly conditional spectral-exclusion theorems for conformally covariant spin-field scaling limits (under Hypotheses (C) and (M)), proved with zero unrefereed-preprint premises and zero Monte Carlo or numerical bootstrap inputs.

---

## 1. Introduction, Scope, and Summary of Results

### 1.1. Model and problem statement

Consider the zero-field, unit-coupling, nearest-neighbor ferromagnetic Ising model on $\mathbb{Z}^3$. For a finite subset $\Lambda \subset \mathbb{Z}^3$, let $E(\Lambda)$ denote the set of unordered nearest-neighbor pairs $\{x, y\} \subset \Lambda$ with $\|x - y\|_1 = 1$. For $\beta \ge 0$, the free-boundary Gibbs expectation of $F : \{-1, 1\}^\Lambda \to \mathbb{R}$ is

$$
\langle F \rangle_{\Lambda, \beta}
:= \frac{1}{Z_{\Lambda, \beta}} \sum_{\sigma \in \{-1, 1\}^\Lambda}
F(\sigma) \exp\!\left(\beta \sum_{\{x, y\} \in E(\Lambda)} \sigma_x \sigma_y\right),
\tag{1.1}
$$

where $Z_{\Lambda, \beta}$ normalizes $\langle 1 \rangle_{\Lambda, \beta} = 1$. The plus-boundary Gibbs expectation $\langle F \rangle_{\Lambda, \beta}^+$ adds the boundary term $\beta \sum_{x \in \Lambda,\, y \in \mathbb{Z}^3 \setminus \Lambda,\, \|x-y\|_1 = 1} \sigma_x$ inside the exponential. Write $\langle \cdot \rangle_\beta$ for the infinite-volume free-boundary Gibbs state (the weak limit of $\langle \cdot \rangle_{\Lambda, \beta}$ as $\Lambda \uparrow \mathbb{Z}^3$), $G_\beta(x) := \langle \sigma_0 \sigma_x \rangle_\beta$, and $m^*(\beta) := \lim_{\Lambda \uparrow \mathbb{Z}^3} \langle \sigma_0 \rangle_{\Lambda, \beta}^+$ for the spontaneous magnetization. The critical inverse temperature is $\beta_c := \inf\{\beta \ge 0 : m^*(\beta) > 0\} \in (0, \infty)$. By the theorem of Aizenman, Duminil-Copin, and Sidoravicius [ADCS15, Theorem 1.2 and Corollary 1.5] (together with $\beta_c \in (1/6, \infty)$ as recalled in [ADCS15, Section 1.1], where $|J| = 6$ for unit-coupling nearest-neighbor $\mathbb{Z}^3$; we also re-prove $\beta_c \ge 1/6$ in Lemma 2.2), we have $m^*(\beta_c) = 0$ and $\langle \cdot \rangle_{\beta_c}$ is the unique infinite-volume Gibbs state at $\beta_c$. This is the **sole external statistical-mechanics theorem** invoked as a premise in this paper (aside from standard functional analysis and complex analysis). All correlation inequalities, reflection positivity, the infrared bound, and the three-dimensional conformal unitarity bounds are proved in full below.

Problem PC-90691 asks to establish a conformal scaling limit of renormalized local lattice observables of $\langle \cdot \rangle_{\beta_c}$ with an Osterwalder–Schrader / reflection-positive Hilbert-space structure (unitarity), and to prove that in the resulting unitary 3D CFT the space of independent, non-null, nonidentity $SO(3)$-scalar conformal primaries with scaling dimension $0 < \Delta < 3$ has dimension exactly one in each internal spin-flip $\mathbb{Z}_2$ sector ($\mathbb{Z}_2$-odd and $\mathbb{Z}_2$-even), across **both** spatial parities (parity-even $0^+$ and parity-odd $0^-$). These assumptions underlie the precision numerical conformal bootstrap islands of Kos, Poland, Simmons-Duffin, and Vichi [KPSDV16] and, in the mixed $(\sigma, \epsilon, T)$ stress-tensor system where parity-odd $\mathbb{Z}_2$-even scalars enter directly, Chang et al. [CDE+25, Table 6] (see also the recent unrefereed numerical spectrum study [CDE+26], which estimates the lightest parity-odd $\mathbb{Z}_2$-even scalar at $\Delta_{\mathrm{odd}} = 10.926226(11)$).

Throughout, we write $e_1, e_2, e_3$ for the standard basis of $\mathbb{Z}^3$, $|x|$ for the Euclidean norm, $\|x\|_1$ and $\|x\|_\infty$ for the $\ell^1$ and $\ell^\infty$ norms, $\tau_x$ for lattice translation acting on observables by $(\tau_x F)(\sigma) := F(\sigma_{\cdot + x})$ (so $\tau_x \sigma_z = \sigma_{z+x}$), and for any spatial bijection $g$ we set $(g F)(\sigma) := F(\sigma \circ g)$ (so $g \sigma_z = \sigma_{g(z)}$). Note that $g(\tau_x F) = \tau_{g(x)}(g F)$ when $g$ is linear, and $\tau_x \tau_y = \tau_{x+y}$. Write $\rho_1, \rho_2, \rho_3$ for the site-centered coordinate reflections reversing $x_1, x_2, x_3$ respectively, $\rho_{ij}$ ($i \ne j$) for the coordinate-swap reflection exchanging $x_i$ and $x_j$, $P := \rho_1 \rho_2 \rho_3 = -I$ for spatial inversion, and $S$ for global spin flip $(SF)(\sigma) := F(-\sigma)$. For an integer $s \ge 1$, put $Q_s := [-s, s]^3 \cap \mathbb{Z}^3$. An observable $V$ has $\mathbb{F}_2^3$-charge $q = (q_0, q_1, q_2) \in \{0, 1\}^3$ if $S V = (-1)^{q_0} V$, $\rho_1 V = (-1)^{q_1} V$, and $\rho_2 V = (-1)^{q_2} V$.

### 1.2. Main results

This paper establishes a **partial result** toward PC-90691, cleanly separated into two parts: pure-lattice theorems on $\mathbb{Z}^3$ (Sections 2–4, assuming no scaling limit) and conditional CFT spectral-exclusion theorems (Sections 5–6, assuming explicitly stated continuum hypotheses (C) and, for Section 6 only, (M)).

The common mechanism is a **two-plane (quadrant) signed Hadamard $H_4$ folding** (Theorem 3.1), adapting the four-copy orthogonal transformation of Lebowitz [Leb74], Percus [Per75], and Ellis, Monroe, and Newman [EMN76] together with the one-plane reflection folding of Messager and Miracle-Sole [MMS77] to any finite zero-field Ising ferromagnet carrying a $\mathbb{Z}_2^2$ reflection-type action. Given two commuting involutions $\gamma_1, \gamma_2$, we form

$$
H_4 := \frac{1}{2}
\begin{pmatrix}
1 & 1 & 1 & 1 \\
1 & 1 & -1 & -1 \\
1 & -1 & 1 & -1 \\
-1 & 1 & 1 & -1
\end{pmatrix},
\qquad
u(x) = (u_0(x), u_1(x), u_2(x), u_3(x))^T := H_4 \bigl(\sigma_x, \sigma_{\gamma_2 x}, \sigma_{\gamma_1 x}, \sigma_{\gamma_1 \gamma_2 x}\bigr)^T.
\tag{1.2}
$$

Note that $H_4$ is orthogonal ($H_4^T H_4 = H_4 H_4^T = I_4$), though not symmetric because its fourth row is negated. Conditional on the orbit-amplitude configuration $\tau_x := (|u_0(x)|, |u_1(x)|, |u_2(x)|, |u_3(x)|)$—which is strictly equivalent to the three mirror overlaps $R_1(x), R_2(x), R_{12}(x)$—every monomial in the variables $u_i(x)$ has nonnegative expectation. Crucially, for $\gamma_1 = \rho_1$ and $\gamma_2 = \rho_2$, both $\rho_3$ and the diagonal swap $\rho_{12}$ preserve the open quadrant $\{x_1 > 0, x_2 > 0\}$ and permute $(u_0, u_1, u_2, u_3)$ with **all positive signs** ($\rho_{12}$ swaps $u_1 \leftrightarrow u_2$ and fixes $u_0, u_3$).

**Part I: Pure-lattice theorems on $\mathbb{Z}^3$ (no scaling-limit assumption).**

1. **Canonical-probe domination (Theorem 3.3).** For every $\beta > 0$, integer $s \ge 1$, $s' := \max(s, 2)$, and $R \ge 2s' + 2$, a four-color binary-parity surgery inside the folded box yields an explicit constant $C(s, \beta) < \infty$ such that for every nonzero charge $q \in \mathbb{F}_2^3 \setminus \{(0,0,0)\}$ and all real observables $V, W$ supported in $Q_s$ of charge $q$, $|\langle V \, \tau_{R e_3} W \rangle_\beta| \le C(s, \beta) \|V\|_\infty \|W\|_\infty \langle u_q(p) \, \tau_{R e_3} u_q(p) \rangle_\beta$ at $p = (1, 1, 0)$. For $q = (1, 1, 1)$ the probe is $u_3(p)$; for $q = (0, 1, 1)$ the probe is the $T_{2g}$ lattice observable $T_{12}^{\mathrm{lat}} := u_1(p) u_2(p) = \frac{1}{2}(\sigma_{1,-1,0}\sigma_{-1,1,0} - \sigma_{1,1,0}\sigma_{-1,-1,0})$; for $q = (0, 1, 0)$ the probe is $u_0(p) u_1(p) = \frac{1}{2}(\sigma_{1,1,0}\sigma_{1,-1,0} - \sigma_{-1,1,0}\sigma_{-1,-1,0})$.

2. **$\mathbb{Z}_2$-odd $O(R^{-4} G)$ and $O(R^{-5})$ decay (Theorem 4.2).** Applying an explicit axial/diagonal transverse second-difference bound (Lemma 4.1, adapted from Damböck [Dam26, `density.md`, Section 1.1] and Huang [Hua26, Section 14.5.2]) twice gives, for all $\beta \ge 0$ and $R \ge 160$, $\langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_\beta = \frac{1}{4} \Delta_{2e_1}^2 \Delta_{2e_2}^2 G_\beta(R e_3) \le 291600\, R^{-4} G_\beta(\lfloor R/25 \rfloor e_1)$. Combining with the self-contained infrared bound $G_\beta(x) \le 66 / \|x\|_\infty$ for $0 \le \beta \le \beta_c$ (Lemma 2.3) gives $\langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_{\beta_c} \le 558122400\, R^{-5}$ for $R \ge 160$. Hence every pair of $\mathbb{Z}_2$-odd, $(\rho_1, \rho_2)$-odd observables $V, W$ in $Q_s$ satisfies $|\langle V \, \tau_{R e_3} W \rangle_{\beta_c}| \le C'(s) \|V\|_\infty \|W\|_\infty R^{-4} G_{\beta_c}(\lfloor R/25 \rfloor e_1) \le C''(s) \|V\|_\infty \|W\|_\infty R^{-5}$ for $R \ge \max(160, 2s'+2)$, and if $V, W$ are odd under all three of $\rho_1, \rho_2, \rho_3$ (in particular, all $A_{1u}$ lattice pseudoscalars and $A_{2u}$ observables), the same bound holds in **all directions** $x \in \mathbb{Z}^3$ with $\|x\|_\infty$ in place of $R$. We also obtain an $O(R^{-2} \mathrm{Cov}_\beta(F_2, \tau_{\lfloor R/5 \rfloor e_3} F_2))$ bound for charge $(0, 1, 0)$ with $F_2 = \sigma_{e_2} \sigma_{-e_2}$.

3. **Opposite-sign reflection-positivity angular rigidity and $\mathbb{Z}_2$-even $O_\varepsilon(R^{-5+\varepsilon})$ decay (Theorem 4.3 and Corollary 4.4).** Because $\rho_1 T_{12}^{\mathrm{lat}} = -T_{12}^{\mathrm{lat}}$ while $\rho_{12} T_{12}^{\mathrm{lat}} = +T_{12}^{\mathrm{lat}}$, the two-point kernel $U(x) = \langle T_{12}^{\mathrm{lat}} \, \tau_x T_{12}^{\mathrm{lat}} \rangle_\beta$ is reflection positive with **opposite signs** across axial and face-diagonal planes. Adapting Qiu's complex-angle Stieltjes argument [Qiu26, Sections 3–4, Theorem 4.3] with a single subtraction (cf. [Dam26, `density.md`, Section 3]), we prove that for every $\varepsilon > 0$ there is a universal constant $C_\varepsilon < \infty$ (independent of $\beta$, non-explicit from compactness) such that $|\langle T_{12}^{\mathrm{lat}} \, \tau_x T_{12}^{\mathrm{lat}} \rangle_\beta| \le C_\varepsilon \|x\|_\infty^{-5+\varepsilon}$ for all $\beta \ge 0$ and all $x \in \mathbb{Z}^3 \setminus \{0\}$. The exponent $5$ is sharp for delayed $T_{2g}$ reflection-positive kernels (Proposition 7.1(3)). Combined with Theorem 3.3, for every $\beta > 0$ and $s \ge 1$, every pair of $\mathbb{Z}_2$-even, $(\rho_1, \rho_2)$-odd observables $V, W$ in $Q_s$ satisfies $|\langle V \, \tau_{R e_3} W \rangle_\beta| \le C(s, \beta, \varepsilon) \|V\|_\infty \|W\|_\infty R^{-5+\varepsilon}$ for all $R \ge 1$, and all-direction $|\langle V \, \tau_x W \rangle_\beta| \le C(s, \beta, \varepsilon) \|V\|_\infty \|W\|_\infty \|x\|_\infty^{-5+\varepsilon}$ holds for all $x \in \mathbb{Z}^3 \setminus \{0\}$ whenever $V, W$ are odd under $\rho_1, \rho_2, \rho_3$ (including all $\mathbb{Z}_2$-even $A_{1u}$ pseudoscalars and $A_{2u}$ observables). In particular, no fixed-support triply reflection-odd local observable of either $\mathbb{Z}_2$ parity can have a nonzero subsequential limit of $R^{2\Delta} \langle V \, \tau_{R e_3} V \rangle_{\beta_c}$ with $\Delta < 5/2$.

**Part II: Conditional CFT spectral-exclusion theorems (under explicit scaling-limit hypotheses).**

Under **Hypothesis (C)** (Section 5.1)—the existence of a subsequential scaling limit of the critical lattice spin Schwinger functions $S_n$ that is continuous on $\mathrm{Conf}_n(\mathbb{R}^3)$, nontrivial with $S_2(x, y) = c_\sigma |x - y|^{-2\Delta_\sigma}$ ($c_\sigma > 0$, $\Delta_\sigma > 0$), and Möbius-covariant of dimension $\Delta_\sigma$, with **no** assumption of discrete spectrum, sphere-germ Markov property, screening, or smoothness of $S_n$—we construct the spin-generated radial Hilbert space $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$ and self-adjoint dilation generator $D \ge 0$ directly from lattice reflection positivity and Möbius covariance, prove $\Delta_\sigma \ge 1/2$, $\mathrm{spec}(D|_{\mathcal{H}_-}) \subset [\Delta_\sigma, \infty)$, and $\mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle}) \subset [2\Delta_\sigma, \infty)$ (Proposition 5.1), and establish continuous-spectrum 3D conformal unitarity on the smooth test-function core $\mathcal{D}_0$ (Lemma 5.2). Then:

4. **Two-plane $H_4$ parity-odd and axial-vector exclusion (Theorem 5.3, conditional on Hypothesis (C)).** Averaging each $u$-monomial over $G = \{1, \rho_3, \rho_{12}, \rho_3 \rho_{12}\}$ gives $\langle u_A, t^D u_A \rangle_{\mathcal{H}} \le 4 \langle \bar u_A, t^D \bar u_A \rangle_{\mathcal{H}}$ and maps the $(\rho_1, \rho_2) = (-1, -1)$ sector into $(\rho_1, \rho_2, \rho_3, \rho_{12}) = (-1, -1, +1, +1)$, which carries $P = +1$ and $SO(3)$ spin $\ell \ge 2$ only. Consequently:
   - $\mathrm{spec}(D|_{\mathcal{H}_+^{\rho_1 = -1, \rho_2 = -1}}) \subset [3, \infty)$. In particular, $\mathcal{H}_+$ contains **no** $\mathbb{Z}_2$-even parity-odd $SO(3)$-scalar ($0^-$) states (hence zero relevant $0^-$ conformal primaries) and **no** $\mathbb{Z}_2$-even axial-vector ($1^+$) states with scaling dimension $\Delta < 3$. This establishes, on $\mathcal{H}_+$ and conditional on Hypothesis (C), the $(\mathbb{Z}_2, P, \ell) = (+, -, 0)$ gap assumption $\Delta \ge 3$ of [CDE+25, Table 6].
   - $\mathrm{spec}(D|_{\mathcal{H}_-^{\rho_1 = -1, \rho_2 = -1}}) \subset [\min(\Delta_\sigma + 2, 3), \infty)$. In particular, every $\mathbb{Z}_2$-odd parity-odd $SO(3)$-scalar ($0^-$) state and every $\mathbb{Z}_2$-odd axial-vector ($1^+$) state in $\mathcal{H}_-$ has $\Delta \ge \min(\Delta_\sigma + 2, 3) \ge 5/2$ (strictly above $5/2$ whenever $\Delta_\sigma > 1/2$).

5. **Companion one-plane and replica $H_2/H_4$ bounds (Theorem 5.4, conditional on Hypothesis (C)).** We obtain $\mathrm{spec}(D|_{\mathcal{H}_-^{\rho_1 = -1}}) \subset [\min(\Delta_\sigma + 1, 2), \infty)$ and $\mathrm{spec}(D|_{\mathcal{H}_+^{\rho_1 = -1}}) \subset [\Delta_\sigma + \min(\Delta_\sigma + 1, 2), \infty)$ (so when $\Delta_\sigma > 1/2$, $\mathcal{H}_+$ has no $1^-$ state at $\Delta = 2$, and $\ker(D - 3) \cap \mathcal{H}_+^{--++}$ consists solely of conserved spin-$2$ parity-even primaries). Writing $E := \inf \mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle})$, two-copy $H_2$ folding with single-replica spin flip $S_1$ yields $\mathrm{spec}(D|_{\mathcal{H}_- \ominus \mathbb{R}|\sigma\rangle}) \subset [E - \Delta_\sigma, \infty)$ (so every $\mathbb{Z}_2$-odd state orthogonal to $|\sigma\rangle$ has $\Delta \ge E - \Delta_\sigma$, and $\ker(D - \Delta_\sigma) \cap \mathcal{H}_- = \mathbb{R}|\sigma\rangle$ whenever $E > 2\Delta_\sigma$) as well as $2\Delta_\sigma \le E \le \inf \mathrm{spec}(D|_{\mathcal{H}_{+, 0, +} \ominus \mathbb{R}|\Omega\rangle}) \le 2\Delta_\sigma + 1$ (giving $E < 3$ whenever $\Delta_\sigma < 1$; recall that if the critical exponent $\eta$ exists, Duminil-Copin and Panis [DCP25, Theorem 1.5] prove $\eta \le 1/2$, corresponding to $\Delta_\sigma = (1 + \eta)/2 \le 3/4$ and hence $E \le 5/2$).

6. **Strict threshold exclusion for $\mathbb{Z}_2$-odd $0^-$ (Theorem 6.1, conditional on Hypotheses (C) and (M)).** Under the additional Hypothesis (M) (Section 6.1: random-field realization with sphere-germ Markov property and $I|_{\mathcal{G}_1} = \mathrm{id}$, purely discrete spectrum of $D$ with finite multiplicities and no finite accumulation point, boundedness of $\Pi_1 e^{-tD} : \mathcal{H} \to L^\infty(\mathbb{P})$ for $t > 0$, uniform two-point bound with exponent $b \in (0, 3/2)$ and $\Delta_\sigma < 3/4$, $S_4 \in C^\infty(\mathrm{Conf}_4(\mathbb{R}^3))$, and $E > 2\Delta_\sigma$), adapting Goel's annular-filter extreme-ray argument [Goe26b, Lemma 2.4] to $\tau$-filtered $H_4$ mirror overlaps shows $\ker(D - (\Delta_\sigma + 2)) \cap \mathcal{H}_{-, 0, -} = \{0\}$, hence $\mathrm{spec}(D|_{\mathcal{H}_{-, 0, -}}) \subset (\Delta_\sigma + 2, \infty)$ (strictly above $\Delta_\sigma + 2$ by discreteness).

### 1.3. Relation to prior work and what remains open

Recent unrefereed December 2026 preprints (none used as premises here) establish the following context. Huang [Hua26] (with $1/2 < \Delta_\sigma < 3/4$) and Chang, Liu, Ma, and Xu [CLMX26a, CLMX26b] claim the existence and uniqueness of a non-Gaussian conformally covariant scaling limit of the critical 3D Ising spin field. On the lattice, the earlier accepted Physics Commons submission #4763 by Yu (and Qian in the pinned manuscript) [YQ26] proves rank-one bounds for fixed local probes up to $o(G_{\beta_c}(x))$ (odd) and $o(G_{\beta_c}(x)^2)$ (even), which are superseded by [Hua26, Theorems 7.1 and 8.2, Lemma 8.1]. For one-plane reflection-odd observables, [Hua26, Theorem 14.12] gives $|\mathrm{Cov}(V, W)| \le C (s/R)^2 (A_R/A_s)^2 \mathbb{E}|V|\mathbb{E}|W|$ for two spin-even cubes of radius $s$, where $A_R$ denotes the scale-$R$ box-averaged two-point function (for fixed $s$, $O(R^{-2} A_R^2)$, whose exponent is $2 + 2p < 5$ when $A_R \asymp R^{-p}$ with $p = 2\Delta_\sigma < 3/2$, and $O(R^{-4})$ using only the infrared bound), while [Hua26, Eq. (14.26)] bounds the one-plane difference-sign crossing probability by $C (s/R) \sqrt{A_R/A_s}$ (giving $O(R^{-2} G(R))$ for two spin-odd reflection-odd cubes and $\Delta \ge \Delta_\sigma + 1$). Note that [Hua26, Theorem 14.12] keeps polynomial dependence on $s$ and $L^1$ norms, whereas our Theorem 4.2 and Corollary 4.4 apply to fixed-support observables with exponential-in-$s^3$ constants $C(s, \beta)$ and $L^\infty$ norms, in exchange for the sharper decay exponents $R^{-4} G_{\beta_c}(\lfloor R/25\rfloor e_1) \le C R^{-5}$ (odd) and $R^{-5+\varepsilon}$ (even) with no unrefereed premises.

In the conditional CFT setting (all conditional on [Hua26]), [Hua26, Lemma 35.3] gives $D \ge 2\Delta_\sigma$ on $\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle$ and $D \ge \Delta_\sigma + c$ (non-explicit $c > 0$) on $\mathcal{H}_- \ominus \mathbb{R}|\sigma\rangle$, and [Hua26, Lemma 35.4] gives $D \ge 1 + 2\Delta_\sigma$ on $\mathcal{H}_+$ states with zero $O(3)$-average. Goel [Goe26a, Theorem 1.1 and Proposition 3.1] proves $2\Delta_\sigma < E < 2.71$ and identifies the bond-energy exponent $2E$ (using a local two-spin-to-bond covariance bound in [Goe26a, Lemma 3.4]). Goel [Goe26b, Theorem 2.1] and independently Xu [Xu26b, Theorem 1.1] prove simplicity of the lowest positive $\mathbb{Z}_2$-even level ($\dim V_E = 1$, a single $O(3)$-scalar primary); we do not re-claim that result. In the proof of [Xu26b, Lemma 3.2], one-plane reflection folding yields $\langle A, t^D A \rangle = O(t^{a_*(1-\xi)})$ for every $\xi \in (0, 1)$ with $a_* = \min\{E + 1, 3\}$ on $\mathbb{Z}_2$-even reflection-odd states. Since Xu [Xu26a, Theorem 1.1 and Corollary 1.2] gives $E < 1.748$ (conditional on single-correlator block expansion and $E \le 3 - 2\Delta_\sigma$ for $2\Delta_\sigma > 313/250$), we have $E + 1 < 2.748 < 3$, leaving $[E + 1, 3)$ open for $\mathbb{Z}_2$-even parity-odd scalars (and leaving the $\mathbb{Z}_2$-odd parity-odd sector at $\Delta_\sigma + 1$). Theorem 5.3 closes $[E + 1, 3)$ in $\mathcal{H}_+$ and raises the $\mathbb{Z}_2$-odd bound to $\min(\Delta_\sigma + 2, 3)$ (and strictly above $\Delta_\sigma + 2$ in Theorem 6.1). Note that our bound $E \le 2\Delta_\sigma + 1$ in Theorem 5.4 is strictly weaker than [Xu26a]'s $E < 1.748$ (and than $E \le 3 - 2\Delta_\sigma$ when $\Delta_\sigma > 1/2$), though it improves the coarse midpoint bounds $E < 2.71$ of [Goe26a, Proposition 3.1] and $E < 2\sqrt{2}$ of [Xu26b, proof of Lemma 2.1] whenever $\Delta_\sigma < 3/4$ (giving $E < 5/2$) in a few lines without conformal blocks (and is the continuum counterpart of the lattice energy lower bound $g(m) \ge c s_{3m}^2 / m^2$ in [Dam26, `density.md`, (D8)]).

**What remains open for PC-90691.** This paper does **not** prove: (i) the existence or uniqueness of the conformal scaling limit (Hypothesis (C)), nor the renormalization of all local lattice observables into a CFT, nor that every renormalized local observable lies in the spin-generated Hilbert space $\mathcal{H}$ (nor Hypothesis (M)); (ii) exclusion of a marginal $\mathbb{Z}_2$-even $0^-$ primary at $\Delta = 3$; (iii) exclusion of $\mathbb{Z}_2$-odd $0^-$ primaries in the remaining window $[\Delta_\sigma + 2, 3)$ under Hypothesis (C) (or $(\Delta_\sigma + 2, 3)$ under Hypotheses (C) and (M)); (iv) exclusion of a second relevant **parity-even** scalar in either $\mathbb{Z}_2$ sector ($\Delta_{\sigma'} \ge 3$ and $\Delta_{\varepsilon'} \ge 3$); or (v) a pure-lattice $O(R^{-6})$ bound for $T_{12}^{\mathrm{lat}}$ or $A_{1u}$ observables, or a pure-lattice bound covering growing-support/subtracted sequences of local observables with diverging coefficients. Section 7 records exact obstructions explaining why three-plane signed Hadamard folding and naive $H_4$ Messager–Miracle-Sole monotonicity fail (Proposition 7.1(1)–(2)), why the exponent $5$ in Theorem 4.3 is sharp (Proposition 7.1(3)), and why Möbius covariance, reflection positivity, Wick domination, and unfiltered $H_2/H_4$ positivity alone cannot force $\Delta_{\sigma'} \ge 3$ or $\Delta_{\varepsilon'} \ge 3$ (Remark 7.2).

### 1.4. Per-result prior-art comparison table

Every numbered lemma, proposition, theorem, and corollary in this paper is classified below.

| Result | Hypotheses | Classification | Closest prior art and relation |
| --- | --- | --- | --- |
| Lemma 2.1 | Pure lattice, $\beta \ge 0$ | independent re-derivation / rigorous certification of known result | [Gri67], [KS68], [Gin70] (GKS-I/II); [FSS76] (RP); [ADCS15, Thm. 1.2, Cor. 1.5] cited for uniqueness at $\beta_c$. |
| Lemma 2.2 | Pure lattice, $\beta \ge 0$ | independent re-derivation / rigorous certification of known result | [GHS70], [Aiz82] (switching); [New75] (Wick domination); cf. [Hua26, Eq. (8.4)]; $\beta_c \ge 1/6$ cf. [ADCS15, Sec. 1.1]. |
| Lemma 2.3 | Pure lattice, $\beta \ge 0$ (part 3: $\beta \le \beta_c$) | independent re-derivation / rigorous certification of known result | [MMS77] (monotonicity); [FSS76] (Gaussian domination); cf. [DCP25, Eq. (1.6)]; explicit $66/\lVert x \rVert_\infty$ using [ADCS15] $m^*(\beta_c)=0$. |
| Theorem 3.1 | Finite $\mathbb{Z}_2^2$ ferromagnet; $\mathbb{Z}^3$, $\beta \ge 0$ | generalization/refinement | [Leb74], [Per75], [EMN76] (4-copy orthogonal transform); [MMS77], [Xu26b, Lem. 3.1, 4.1] (1-plane/2-copy folding); unified $\tau$-filtered $\mathbb{Z}_2^2$ folding and 4-color HT expansion. |
| Corollary 3.2 | Pure lattice, $\beta \ge 0$ | new | Scale-free $(\rho_3, \rho_{12})$ averaging bounds (factors $2, 4, 8$) from Theorem 3.1. |
| Theorem 3.3 | Pure lattice, $\beta > 0$, fixed $s \ge 1$ | new | Compare [Goe26a, Lem. 3.4] (unreflected even pair-to-bond covariance) and [Hua26, Thm. 14.12] (1-plane crossing); explicit 4-color parity surgery for all 7 nonzero charges. |
| Lemma 4.1 | Pure lattice, $\beta \ge 0$, $R \ge 32$ | generalization/refinement | Adapted from [Dam26, `density.md`, Sec. 1.1, (D5)–(D6)] and [Hua26, Sec. 14.5.2, p. 77] to observables on $\{x_1 = x_3 = 0\}$ with explicit constant $180$. |
| Theorem 4.2 | Pure lattice, $\beta \ge 0$ (parts 2–3: $\beta > 0$; $R^{-5}$: $\beta \le \beta_c$) | new | Improves [YQ26] ($o(G)$) and [Hua26, Eq. (14.26)] ($O(R^{-2} G)$) to $O(R^{-4} G_\beta(\lfloor R/25\rfloor e_1))$ and $O(R^{-5})$ for fixed-support $\mathbb{Z}_2$-odd $(\rho_1,\rho_2)$-odd probes; also charge $(0,1,0)$. |
| Theorem 4.3 | Delayed $T_{2g}$ RP kernel; $\mathbb{Z}^3$, $\beta \ge 0$ | new | Adapts [Qiu26, Sec. 3–4, Thm. 4.3] with one subtraction (cf. [Dam26, `density.md`, Sec. 3]) to opposite-sign axial/diagonal mirrors, giving $O_\varepsilon(\lVert x \rVert_\infty^{-5+\varepsilon})$ uniformly in $\beta \ge 0$. |
| Corollary 4.4 | Pure lattice, $\beta > 0$, fixed $s \ge 1$ | new | Improves [YQ26] ($o(G^2)$) and [Hua26, Thm. 14.12] ($O(R^{-2} A_R^2)$) to $O_\varepsilon(R^{-5+\varepsilon})$ for fixed-support $\mathbb{Z}_2$-even $(\rho_1,\rho_2)$-odd and triply odd probes; excludes $\Delta < 5/2$. |
| Proposition 5.1 | Conditional: Hypothesis (C) | independent re-derivation / rigorous certification of known result | [Eva67], [Min98, Eq. (2.58)] ($\Delta_\sigma \ge 1/2$); cf. [Hua26, Sec. 35.2, Lem. 35.3] ($D \ge 2\Delta_\sigma$ on $\mathcal{H}_+ \ominus \mathbb{R}\lvert\Omega\rangle$), proved here via 4-copy $H_4$ without germ-Markov. |
| Lemma 5.2 | Conditional: Hypothesis (C) | generalization/refinement | [Eva67], [Min98, Eqs. (2.42)–(2.44)] (cf. [Mac77] in $d=4$); extends [Hua26, Sec. 35.4] from discrete to arbitrary spectrum of $D$ on $\mathcal{D}_0$ via Laplace-transform uniqueness. |
| Theorem 5.3 | Conditional: Hypothesis (C) | new | Improves [Hua26, Lem. 35.4] ($1+2\Delta_\sigma$) and [Xu26b, Lem. 3.2] ($\min\{E+1, 3\}$) to $D \ge 3$ on $\mathcal{H}_+^{--}$, and [Hua26, Eq. (14.26)] ($\Delta_\sigma+1$) to $\min(\Delta_\sigma+2, 3)$ on $\mathcal{H}_-^{--}$. |
| Theorem 5.4 | Conditional: Hypothesis (C) | generalization/refinement | Recovers [Hua26, Lem. 35.4] and (14.26) under Hypothesis (C); adds explicit $D \ge E - \Delta_\sigma$ on $\mathcal{H}_- \ominus \mathbb{R}\lvert\sigma\rangle$ (cf. [Hua26, Lem. 35.3]) and $E \le 2\Delta_\sigma + 1$ (cf. [Dam26, (VII), (D8)], [Goe26a, Prop. 3.1], [Xu26b, Lem. 2.1], [Xu26a, Cor. 1.2]). |
| Theorem 6.1 | Conditional: Hypotheses (C) and (M) | new | Adapts [Goe26b, Lem. 2.4] to $\tau$-filtered $H_4$ mirror overlaps to prove $\ker(D - (\Delta_\sigma + 2)) \cap \mathcal{H}_{-, 0, -} = \{0\}$. |
| Proposition 7.1 | Finite graphs / 3D massless GFF | new | Exact $H_8$ sign obstruction (0/256), rational $H_4$ MMS counterexample, and exact $R^{-5}$ sharpness of Theorem 4.3. |

---

## 2. Self-Contained Lattice Preliminaries

Let $\mathcal{N} := \{\pm e_i : 1 \le i \le 3\} \cup \{\pm e_i \pm e_j : 1 \le i < j \le 3\}$ be the set of $18$ axial and face-diagonal primitive vectors in $\mathbb{Z}^3$. For $v \in \mathcal{N}$, $|v|^2 \in \{1, 2\}$, and the orthogonal reflection across $v^\perp = \{x \in \mathbb{R}^3 : x \cdot v = 0\}$ is $\vartheta_v(x) := x - \frac{2(x \cdot v)}{|v|^2} v$, which preserves $\mathbb{Z}^3$.

**Lemma 2.1 (GKS inequalities, free state, reflection positivity, and transfer contractions).**
1. *Let $V$ be a finite set and $J_A \ge 0$ for all $A \subset V$. Under the probability measure $\mu(\sigma) \propto \exp(\sum_{A \subset V} J_A \sigma_A)$ on $\{-1, 1\}^V$ (where $\sigma_A := \prod_{x \in A} \sigma_x$, $\sigma_\emptyset := 1$), we have $\mu(\sigma_B) \ge 0$ and $\mu(\sigma_B \sigma_C) \ge \mu(\sigma_B) \mu(\sigma_C)$ for all $B, C \subset V$.*
2. *For every $\beta \ge 0$, as finite subsets $\Lambda \uparrow \mathbb{Z}^3$ along any exhaustion, $\langle \cdot \rangle_{\Lambda, \beta}$ converges weakly to a unique translation-invariant, $O_h$-invariant, spin-flip-invariant probability measure $\langle \cdot \rangle_\beta$ on $\{-1, 1\}^{\mathbb{Z}^3}$, with $\langle \sigma_B \rangle_\beta$ nondecreasing in $\beta$. At $\beta = \beta_c$, $\langle \cdot \rangle_{\beta_c}$ is the unique infinite-volume Gibbs state.*
3. *For every $\beta \ge 0$, $\langle \cdot \rangle_\beta$ is reflection positive across every axial site plane $\{x_i = c\}$ ($c \in \mathbb{Z}$), every axial bond plane $\{x_i = c + \frac{1}{2}\}$ ($c \in \mathbb{Z}$), and every face-diagonal site plane $\{x \cdot v = c\}$ ($v = \pm e_i \pm e_j$, $c \in \mathbb{Z}$): if $\vartheta$ is the reflection across such a plane and $A$ is a real local observable supported in the closed half-space on one side of it, then $\langle A \cdot \vartheta A \rangle_\beta \ge 0$.*
4. *For each $v \in \mathcal{N}$, let $\mathcal{A}_v$ be the space of real local observables supported in $\{x \in \mathbb{Z}^3 : x \cdot v \ge 0\}$, equipped with the positive semidefinite symmetric bilinear form $(A, B)_v := \langle A \cdot \vartheta_v B \rangle_\beta$, and let $\mathcal{K}_v$ be the real Hilbert space obtained by quotienting out null vectors and completing. Then the shift $[A] \mapsto [\tau_v A]$ is well-defined and extends uniquely to a self-adjoint operator $T_v$ on $\mathcal{K}_v$ satisfying $0 \le T_v \le I$.*

*Proof.* (1) This is the classical Griffiths–Kelly–Sherman inequality [Gri67, KS68], proved via Ginibre's duplicate-variable argument [Gin70]. Expanding $\exp(\sum_A J_A \sigma_A)$ gives a series with nonnegative coefficients in $\sigma_D$, and $\sum_\sigma \sigma_D = 2^{|V|} \mathbf{1}_{D = \emptyset} \ge 0$, proving $\mu(\sigma_B) \ge 0$. For two independent copies $\sigma, \sigma'$, set $\eta_x := \sigma_x \sigma'_x \in \{-1, 1\}$ (so $\sigma'_A = \sigma_A \eta_A$ and $\sigma_A + \sigma'_A = \sigma_A(1 + \eta_A)$). Then

$$
Z^2 \bigl(\mu(\sigma_B \sigma_C) - \mu(\sigma_B)\mu(\sigma_C)\bigr)
= \sum_{\eta \in \{-1, 1\}^V} (1 - \eta_C) \sum_{\sigma \in \{-1, 1\}^V} \sigma_B \sigma_C \exp\!\left(\sum_{A \subset V} J_A (1 + \eta_A) \sigma_A\right).
$$

For each fixed $\eta$, we have $1 - \eta_C \in \{0, 2\}$ and $J_A(1 + \eta_A) \ge 0$, so the inner sum is nonnegative by the first inequality.

(2) Since $\partial_{J_A} \mu(\sigma_B) = \mu(\sigma_B \sigma_A) - \mu(\sigma_B)\mu(\sigma_A) \ge 0$, increasing $\Lambda$ (viewing $\Lambda_1 \subset \Lambda_2$ by setting $J_e = 0$ on $E(\Lambda_2) \setminus E(\Lambda_1)$) and increasing $\beta$ both weakly increase $\langle \sigma_B \rangle_{\Lambda, \beta} \in [0, 1]$. Hence $\langle \sigma_B \rangle_\beta := \sup_{\Lambda \text{ finite}} \langle \sigma_B \rangle_{\Lambda, \beta}$ is the limit along every exhaustion $\Lambda \uparrow \mathbb{Z}^3$. Since every local observable is a finite linear combination of $\sigma_B$, weak convergence follows (and gives a Borel probability measure by Kolmogorov extension). Invariance under translations and $O_h$ follows by applying the symmetry to the exhaustion $\Lambda_L = [-L, L]^3 \cap \mathbb{Z}^3$; spin-flip invariance holds in every finite box. Uniqueness at $\beta_c$ follows from [ADCS15, Theorem 1.2 and Corollary 1.5].

(3) By translation and $O_h$ invariance (noting that for $v = e_1 - e_2$, $e_1 \cdot v = 1$, so translating by $c e_1$ shifts $\{x \cdot v = 0\}$ to $\{x \cdot v = c\}$), it suffices to check $\{x_1 = 0\}$, $\{x_1 - x_2 = 0\}$, and $\{x_1 = \frac{1}{2}\}$. For a site mirror $\vartheta \in \{\vartheta_{e_1}, \vartheta_{e_1 - e_2}\}$, the box $\Lambda_L = [-L, L]^3 \cap \mathbb{Z}^3$ is $\vartheta$-invariant, and no nearest-neighbor edge joins $\{x \cdot v \ge 1\}$ to $\{x \cdot v \le -1\}$ because $|(x - y) \cdot v| \le 1$ whenever $\|x - y\|_1 = 1$. Conditioning on the spins $\sigma_0$ on $\Lambda_L \cap \{x \cdot v = 0\}$, the Hamiltonian splits as $H_0(\sigma_0) + H_+(\sigma_+, \sigma_0) + H_+(\vartheta \sigma_-, \sigma_0)$, so for $A$ supported in $\Lambda_L \cap \{x \cdot v \ge 0\}$, $\langle A \cdot \vartheta A \rangle_{\Lambda_L, \beta} = \langle \langle A \mid \sigma_0 \rangle_{\Lambda_L, \beta}^2 \rangle_{\Lambda_L, \beta} \ge 0$. For the bond mirror $\vartheta_b(x_1, x_2, x_3) = (1 - x_1, x_2, x_3)$, take $\Lambda_L' = ([-(L-1), L] \times [-L, L]^2) \cap \mathbb{Z}^3$. The edges crossing $\{x_1 = \frac{1}{2}\}$ are precisely $\{z, \vartheta_b z\}$ for $z \in \Lambda_L'$ with $z_1 = 1$. Expanding $\prod_z \exp(\beta \sigma_z \sigma_{\vartheta_b z}) = \prod_z \cosh\beta \,(1 + (\tanh\beta) \sigma_z \sigma_{\vartheta_b z})$ gives a sum over subsets $S$ of nonnegative weights $(\tanh\beta)^{|S|}$ times $\bigl(\sum_{\sigma_+} e^{-H_+(\sigma_+)} A(\sigma_+) \sigma_S\bigr)^2 \ge 0$, where $-H_+(\sigma_+) := \beta \sum_{e \in E(\Lambda_L' \cap \{x_1 \ge 1\})} \sigma_e$. Letting $L \to \infty$ gives $\langle A \cdot \vartheta A \rangle_\beta \ge 0$ (cf. [FSS76]).

(4) Symmetry of $(\cdot, \cdot)_v$ holds because $\vartheta_v$ is an involution preserving $\langle \cdot \rangle_\beta$. For $A, B \in \mathcal{A}_v$, $\tau_v A \in \mathcal{A}_v$ and $\vartheta_v(\tau_v B) = \tau_{-v}(\vartheta_v B)$, so by translation invariance $(A, \tau_v B)_v = \langle A \cdot \tau_{-v} \vartheta_v B \rangle_\beta = \langle \tau_v A \cdot \vartheta_v B \rangle_\beta = (\tau_v A, B)_v$. Moreover, $\tau_{-v} \vartheta_v$ maps $x \mapsto x - \frac{2(x \cdot v)}{|v|^2} v - v = x - \frac{2(x \cdot v + |v|^2/2)}{|v|^2} v$, which is the reflection across $\{x \cdot v = -|v|^2/2\}$ (the axial bond plane $\{x \cdot v = -\frac{1}{2}\}$ when $|v|^2 = 1$, and the diagonal site plane $\{x \cdot v = -1\}$ when $|v|^2 = 2$). Since $\{x \cdot v \ge 0\} \subset \{x \cdot v \ge -|v|^2/2\}$, part (3) yields $(A, \tau_v A)_v \ge 0$. Finally, setting $\|A\|_v := (A, A)_v^{1/2}$, Cauchy–Schwarz gives $\|\tau_v A\|_v^2 = (A, \tau_{2v} A)_v \le \|A\|_v \|\tau_{2v} A\|_v$. Iterating $k$ times yields $\|\tau_v A\|_v \le \|A\|_v^{1 - 2^{-k}} \|\tau_{2^k v} A\|_v^{2^{-k}} \le \|A\|_v^{1 - 2^{-k}} \|A\|_\infty^{2^{-k}}$ since $\|\tau_{m v} A\|_v^2 \le \|A\|_\infty^2$. Letting $k \to \infty$ gives $\|\tau_v A\|_v \le \|A\|_v$. Thus $\tau_v$ preserves null vectors and extends to a bounded self-adjoint operator $T_v$ on $\mathcal{K}_v$ with $0 \le T_v \le I$. $\square$

**Lemma 2.2 (Random-current switching, pairing bound, Wick domination, and $\beta_c \ge 1/6$).**
*Let $(V, E)$ be a finite simple graph with edge couplings $J_e \ge 0$, and let $\langle \cdot \rangle$ be its zero-field Ising Gibbs expectation. For a finite labelled tuple (allowing repeated vertices) $I = (z_1, \dots, z_m)$ in $V$, write $S(I) := \langle \prod_{r=1}^m \sigma_{z_r} \rangle$, with $S(\emptyset) := 1$.*
1. *For any two finite tuples $U, W$ of odd length,*

$$
0 \le S(U W) \le \sum_{u \in U} \sum_{w \in W} \langle \sigma_{z_u} \sigma_{z_w} \rangle \, S\bigl((U \setminus \{u\})(W \setminus \{w\})\bigr),
\tag{2.1}
$$

   *where $U \setminus \{u\}$ removes the single index $u$ from the tuple $U$ and concatenation joins tuples.*
2. *(Wick domination.) For every integer $k \ge 1$ and every tuple $(z_1, \dots, z_{2k})$ in $V$,*

$$
0 \le \left\langle \prod_{r=1}^{2k} \sigma_{z_r} \right\rangle \le \sum_{\pi} \prod_{\{a, b\} \in \pi} \langle \sigma_{z_a} \sigma_{z_b} \rangle,
\tag{2.2}
$$

   *summing over all $(2k)! / (2^k k!)$ pairings $\pi$ of $\{1, \dots, 2k\}$. Both (2.1) and (2.2) pass to $\langle \cdot \rangle_\beta$ on $\mathbb{Z}^3$.*
3. *On $\mathbb{Z}^3$, $m^*(\beta)$ is well-defined and satisfies $m^*(\beta) = 0$ for all $\beta \in [0, 1/6]$; in particular $\beta_c \ge 1/6$.*

*Proof.* (1) We use the random-current switching lemma [GHS70, Aiz82] (cf. [Hua26, Eq. (8.4)]). For a current $n : E \to \mathbb{Z}_{\ge 0}$, put $w(n) := \prod_{e \in E} J_e^{n_e}/n_e!$ and $\partial n := \{x \in V : \sum_{e \ni x} n_e \text{ is odd}\}$. Expanding $\prod_{e = \{x, y\}} \exp(J_e \sigma_x \sigma_y)$ and summing over $\sigma \in \{-1, 1\}^V$ yields $Z \langle \sigma_A \rangle = 2^{|V|} \sum_{\partial n = A} w(n)$ for every $A \subset V$. For two currents $n_1, n_2$ with sum $m = n_1 + n_2$, we have $w(n_1) w(n_2) = w(m) \prod_{e \in E} \binom{m_e}{n_{1, e}}$, which sums over all subsets $\kappa_1$ of the labelled multigraph $M(m)$ (having $m_e$ parallel copies of each $e \in E$) with $\partial \kappa_1 = \partial n_1$ and $\partial(M(m) \setminus \kappa_1) = \partial n_2$. For any $A, B \subset V$ and any $m$ with $\partial m = A \triangle B$, there exists a subset $\kappa_0 \subset M(m)$ with $\partial \kappa_0 = B$ if and only if every connected component of $M(m)$ meets $B$ in an even number of vertices (pair the elements of $B$ within each component along paths in $M(m)$ and take the symmetric difference; write $m \in \mathcal{F}_B$ for this event). Choosing one such $\kappa_0$ deterministically as a function of $m$, the involution $\kappa_1 \mapsto \kappa_1 \triangle \kappa_0$ gives a bijection between $\{\kappa_1 \subset M(m) : \partial \kappa_1 = A \triangle B\}$ and $\{\kappa_1 \subset M(m) : \partial \kappa_1 = A\}$. Hence, for any bounded function $F$,

$$
\sum_{\partial n_1 = A \triangle B,\, \partial n_2 = \emptyset} w(n_1) w(n_2) F(n_1 + n_2) \mathbf{1}_{n_1 + n_2 \in \mathcal{F}_B}
= \sum_{\partial n_1 = A,\, \partial n_2 = B} w(n_1) w(n_2) F(n_1 + n_2).
$$

For a tuple $I$, let $\mathrm{odd}(I) \subset V$ be the set of vertices occurring an odd number of times in $I$, so $\prod_{r \in I} \sigma_{z_r} = \sigma_{\mathrm{odd}(I)}$. Set $C := \mathrm{odd}(UW)$. Whenever $\partial n_1 = C$ and $\partial n_2 = \emptyset$, every connected component $K$ of $M(n_1 + n_2)$ satisfies $|K \cap C| \equiv 0 \pmod 2$, so the total number of indices of $U$ and $W$ mapped into $K$ is even. Because $|U|$ is odd, at least one component $K$ contains an odd number of indices of $U$, hence also an odd number of indices of $W$. Thus there exist $u \in U$ and $w \in W$ such that $z_u$ and $z_w$ lie in the same component of $M(n_1 + n_2)$, i.e., $n_1 + n_2 \in \mathcal{F}_{B_{u, w}}$ for $B_{u, w} := \{z_u\} \triangle \{z_w\}$. Applying the union bound and the switching identity with $A = C \triangle B_{u, w} = \mathrm{odd}((U \setminus \{u\})(W \setminus \{w\}))$ and $F \equiv 1$, then dividing by $Z^2 / 2^{2|V|}$, yields (2.1). Nonnegativity holds by Lemma 2.1(1).

(2) This is Newman's Gaussian inequality [New75]. Apply (2.1) with $U = (z_1)$ and $W = (z_2, \dots, z_{2k})$ and induct on $k$. Passing to the limit along $\Lambda_L \uparrow \mathbb{Z}^3$ yields (2.1) and (2.2) for $\langle \cdot \rangle_\beta$.

(3) For any finite $\Lambda \subset \mathbb{Z}^3$ containing $0$, represent $\langle \cdot \rangle_{\Lambda, \beta}^+$ as a zero-field ferromagnet on $\Lambda \cup \{g\}$ (with a ghost vertex $g$) by setting $J_{\{x, g\}} := \beta |\{y \in \mathbb{Z}^3 \setminus \Lambda : \|x - y\|_1 = 1\}|$; by spin-flip symmetry, $\langle \sigma_x \rangle_{\Lambda, \beta}^+ = \langle \sigma_x \sigma_g \rangle_{\Lambda \cup \{g\}}$. If $\Lambda_1 \subset \Lambda_2$, adding $h \sum_{x \in \Lambda_2 \setminus \Lambda_1} \sigma_x \sigma_g$ and letting $h \to \infty$ gives $\langle \sigma_0 \rangle_{\Lambda_2, \beta}^+ \le \langle \sigma_0 \rangle_{\Lambda_1, \beta}^+$ by Lemma 2.1(1), so $m^*(\beta) = \inf_\Lambda \langle \sigma_0 \rangle_{\Lambda, \beta}^+$ exists and $\lim_{\Lambda \uparrow \mathbb{Z}^3} \langle \sigma_y \rangle_{\Lambda, \beta}^+ = m^*(\beta)$ for every $y \in \mathbb{Z}^3$. Now assume $N(0) := \{\pm e_1, \pm e_2, \pm e_3\} \subset \Lambda$, put $t := \tanh \beta \ge 0$, and let $\langle \cdot \rangle'$ denote the zero-field model on $(\Lambda \setminus \{0\}) \cup \{g\}$ obtained by deleting $0$ and its six incident edges. Expanding $\prod_{y \in N(0)} (1 + t \sigma_0 \sigma_y)$ and summing over $\sigma_0 \in \{-1, 1\}$ gives

$$
\langle \sigma_0 \sigma_g \rangle_{\Lambda \cup \{g\}}
= \frac{\sum_{S \subset N(0),\, |S| \text{ odd}} t^{|S|} \langle \sigma_S \sigma_g \rangle'}{\sum_{T \subset N(0),\, |T| \text{ even}} t^{|T|} \langle \sigma_T \rangle'}.
$$

By (2.1) applied to $U = S$ and $W = (g)$, $\langle \sigma_S \sigma_g \rangle' \le \sum_{y \in S} \langle \sigma_y \sigma_g \rangle' \langle \sigma_{S \setminus \{y\}} \rangle'$. Writing $T = S \setminus \{y\}$ and using $\langle \sigma_T \rangle' \ge 0$ and $\langle \sigma_y \sigma_g \rangle' \le \langle \sigma_y \sigma_g \rangle_{\Lambda \cup \{g\}}$ (Lemma 2.1(1)), the numerator is bounded by $t \bigl(\sum_{y \in N(0)} \langle \sigma_y \sigma_g \rangle_{\Lambda \cup \{g\}}\bigr) \sum_{T \subset N(0),\, |T| \text{ even}} t^{|T|} \langle \sigma_T \rangle'$. Dividing and letting $\Lambda \uparrow \mathbb{Z}^3$ gives $m^*(\beta) \le 6 (\tanh \beta) m^*(\beta)$. For $0 < \beta \le 1/6$, since $(\tanh x)' = \mathrm{sech}^2 x < 1$ on $(0, \infty)$, we have $6 \tanh \beta < 6\beta \le 1$, forcing $m^*(\beta) = 0$ (and $m^*(0) = 0$ trivially). Hence $\beta_c \ge 1/6$. $\square$

**Lemma 2.3 (One-plane $H_2$ folding, MMS monotonicity, and explicit infrared bound).**
1. *Let $(V, E)$ be a finite simple graph with an automorphism $\gamma$ ($\gamma^2 = \mathrm{id}$), $\gamma$-invariant couplings $J_e \ge 0$, and a set $V_+ \subset V$ meeting each $\{1, \gamma\}$-orbit once, such that every edge $e \in E$ is either of the form $\{x, y\}$ or $\{\gamma x, \gamma y\}$ with distinct $x, y \in V_+$, or of the form $\{x, \gamma x\}$ with $x \in V_+$. Put $U_x := \frac{1}{2}(\sigma_x + \sigma_{\gamma x})$ and $V_x := \frac{1}{2}(\sigma_x - \sigma_{\gamma x})$ for $x \in V_+$, and $R_x := \sigma_x \sigma_{\gamma x}$. Then for every nonnegative function $F(R)$ and every finite monomial $M$ in $\{U_x, V_x : x \in V_+\}$, $\langle F(R) M \rangle \ge 0$.*
2. *For all $\beta \ge 0$, $m \mapsto G_\beta(m e_1)$ is nonincreasing on $\mathbb{Z}_{\ge 0}$, and for every $z \in \mathbb{Z}^3$,*

$$
G_\beta(\|z\|_1 e_1) \le G_\beta(z) \le G_\beta(\|z\|_\infty e_1).
\tag{2.3}
$$

3. *For all $0 \le \beta \le \beta_c$ and every $x \in \mathbb{Z}^3 \setminus \{0\}$,*

$$
G_\beta(x) \le \frac{66}{\|x\|_\infty}.
\tag{2.4}
$$

*Proof.* (1) For each $x \in V_+$, given $R_x = +1$ we have $U_x \in \{-1, 1\}$ and $V_x = 0$ (which is always the case when $\gamma x = x$); given $R_x = -1$ we have $U_x = 0$ and $V_x \in \{-1, 1\}$. For distinct $x, y \in V_+$, $\sigma_x \sigma_y + \sigma_{\gamma x} \sigma_{\gamma y} = 2(U_x U_y + V_x V_y)$, so the $\gamma$-orbit of $\{x, y\}$ contributes $m_{xy} J_{\{x, y\}} (U_x U_y + V_x V_y)$ where $m_{xy} \in \{1, 2\}$ is the orbit size of the edge. Each intra-orbit edge $\{x, \gamma x\}$ contributes $J_{\{x, \gamma x\}} R_x$, which depends only on $R$. Thus, conditional on $R$, the active variables $\{U_x : R_x = +1\}$ and $\{V_x : R_x = -1\}$ form two independent zero-field Ising ferromagnets. By Lemma 2.1(1), $\langle M \mid R \rangle \ge 0$; multiplying by $F(R) \ge 0$ and averaging yields $\langle F(R) M \rangle \ge 0$.

(2) By Lemma 2.1(4), $G_\beta(m e_1) = ([\sigma_0], T_{e_1}^m [\sigma_0])_{e_1}$ with $0 \le T_{e_1} \le I$, so $m \mapsto G_\beta(m e_1)$ is nonincreasing and nonnegative. By $O_h$ invariance assume $z_1 \ge z_2 \ge z_3 \ge 0$. Reflecting across $\{x_1 = z_1/2\}$ (site mirror if $z_1$ is even, bond mirror if $z_1$ is odd), Cauchy–Schwarz for Lemma 2.1(3) gives $G_\beta(z) \le \langle \sigma_0 \sigma_{z_1 e_1} \rangle_\beta^{1/2} \langle \sigma_z \sigma_{z - z_1 e_1} \rangle_\beta^{1/2} = G_\beta(z_1 e_1) = G_\beta(\|z\|_\infty e_1)$. For the lower bound [MMS77], let $\gamma$ be the reflection across $\{x_1 - x_2 = z_1\}$, i.e., $\gamma(x) = x - (x_1 - x_2 - z_1)(e_1 - e_2)$. For $L > \|z\|_1$, the box $\Lambda = z_1 e_1 + ([-L, L]^3 \cap \mathbb{Z}^3)$ is $\gamma$-invariant, and $V_+ = \Lambda \cap \{x_1 - x_2 \le z_1\}$ satisfies the hypothesis of (1) because no nearest-neighbor edge crosses $\{x_1 - x_2 = z_1\}$ without hitting it. Both $0$ (since $0 \le z_1$) and $z$ (since $z_1 - z_2 \le z_1$) lie in $V_+$, and $\gamma(z) = (z_1 + z_2, 0, z_3)$. By (1) and $\gamma$-invariance, $0 \le 4 \langle V_0 V_z \rangle_{\Lambda, \beta} = 2(\langle \sigma_0 \sigma_z \rangle_{\Lambda, \beta} - \langle \sigma_0 \sigma_{\gamma(z)} \rangle_{\Lambda, \beta})$. Letting $L \to \infty$ gives $G_\beta(z) \ge G_\beta(z_1 + z_2, 0, z_3)$. Repeating with the reflection across $\{x_1 - x_3 = z_1 + z_2\}$ gives $G_\beta(z_1 + z_2, 0, z_3) \ge G_\beta(\|z\|_1 e_1)$.

(3) By Lemma 2.1(2) and (2.3), it suffices to prove $G_{\beta_c}(m e_1) \le 66/m$ for all integers $m \ge 1$. We first prove the torus Gaussian domination bound of Fröhlich, Simon, and Spencer [FSS76] on $\mathbb{T}_L := (\mathbb{Z}/L\mathbb{Z})^3$ for even $L = 2M \ge 4$ and $\beta > 0$ (so $\mathbb{T}_L$ has no parallel edges). For $h : \mathbb{T}_L \to \mathbb{R}$, define

$$
Z(h) := \sum_{\sigma \in \{-1, 1\}^{\mathbb{T}_L}} \exp\!\left(-\frac{\beta}{2} \sum_{\{x, y\} \in E(\mathbb{T}_L)} \bigl((\sigma_x - h_x) - (\sigma_y - h_y)\bigr)^2\right).
$$

Note that $Z(h)$ is unchanged by adding a constant to $h$, and $Z(0) = e^{-\beta |E(\mathbb{T}_L)|} Z_{\mathbb{T}_L, \beta}$ since $(\sigma_x - \sigma_y)^2 = 2 - 2\sigma_x \sigma_y$. On $\{h : h_0 = 0\}$, if $\max_x |h_x| = R > 6M$, some edge along a path of length at most $3M$ from $0$ satisfies $|h_x - h_y| \ge R/(3M)$, so $Z(h) \le 2^{L^3} \exp(-\frac{\beta}{2}(R/(3M) - 2)^2) \to 0$ as $R \to \infty$. By continuity, $Z$ attains its global maximum $M_* > 0$. Among all $h$ with $Z(h) = M_*$, choose one maximizing the integer $N(h) := |\{\{x, y\} \in E(\mathbb{T}_L) : h_x = h_y\}|$. Suppose for contradiction that some edge $e_0 = \{x_0, x_0 + e_j\}$ has $h_{x_0} \ne h_{x_0 + e_j}$. Put $c := (x_0)_j$, partition $\mathbb{T}_L$ into $\Lambda_+ := \{x : (x_j - c) \bmod L \in \{1, \dots, M\}\}$ and $\Lambda_- := \mathbb{T}_L \setminus \Lambda_+$, and define the involution $\vartheta(x)$ replacing $x_j$ by $(2c + 1 - x_j) \bmod L$. Since $M \ge 2$, the set $E_c$ of edges joining $\Lambda_+$ to $\Lambda_-$ has size $|E_c| = 2L^2$, contains $e_0$, and pairs each $y \in \partial_+ := \{x : (x_j - c) \bmod L \in \{1, M\}\}$ with the unique neighbor $\vartheta y \in \Lambda_-$. For each $y \in \partial_+$,

$$
-\frac{\beta}{2}\bigl((\sigma_y - h_y) - (\sigma_{\vartheta y} - h_{\vartheta y})\bigr)^2
= -\frac{\beta}{2}(\sigma_y - h_y)^2 - \frac{\beta}{2}(\sigma_{\vartheta y} - h_{\vartheta y})^2 + \beta (\sigma_y - h_y)(\sigma_{\vartheta y} - h_{\vartheta y}).
$$

Expanding $\prod_{y \in \partial_+} \exp(\beta(\sigma_y - h_y)(\sigma_{\vartheta y} - h_{\vartheta y}))$ into its absolutely convergent power series in $n : \partial_+ \to \mathbb{Z}_{\ge 0}$ with weights $w(n) = \prod_{y \in \partial_+} \beta^{n_y}/n_y! \ge 0$ gives $Z(h) = \sum_n w(n) A_+(n) A_-(n)$, where $A_+(n)$ depends only on $h|_{\Lambda_+}$ and $A_-(n)$ only on $h|_{\Lambda_-}$. Defining $h_+$ to equal $h$ on $\Lambda_+$ and $h \circ \vartheta$ on $\Lambda_-$, and $h_-$ symmetrically from $h|_{\Lambda_-}$, we have $\sum_n w(n) A_\pm(n)^2 = Z(h_\pm)$. Cauchy–Schwarz gives $M_* = Z(h) \le Z(h_+)^{1/2} Z(h_-)^{1/2} \le M_*$, so $Z(h_+) = Z(h_-) = M_*$. Writing $N_+, N_-, N_c$ for the numbers of equal-$h$ edges in $E(\Lambda_+), E(\Lambda_-), E_c$, we have $N_c \le |E_c| - 1$ (since $e_0 \in E_c$), whereas $h_\pm$ is equal across every edge of $E_c$, so $N(h_+) + N(h_-) = 2(N_+ + N_- + |E_c|) > 2(N_+ + N_- + N_c) = 2 N(h)$. Thus $\max(N(h_+), N(h_-)) > N(h)$, a contradiction. Hence $h$ is constant and $Z(h) \le Z(0)$ for all $h : \mathbb{T}_L \to \mathbb{R}$.

Replacing $h$ by $\varepsilon h$ and computing $\left.\frac{d^2}{d\varepsilon^2} \log Z(\varepsilon h)\right|_{\varepsilon = 0} \le 0$ (using $\langle \sigma_x \rangle_{\mathbb{T}_L, \beta} = 0$) gives

$$
\beta^2 \left\langle \left(\sum_{x \in \mathbb{T}_L} \sigma_x (-\Delta h)_x\right)^2 \right\rangle_{\mathbb{T}_L, \beta}
\le \beta \sum_{\{x, y\} \in E(\mathbb{T}_L)} (h_x - h_y)^2
= \beta \sum_{x \in \mathbb{T}_L} h_x (-\Delta h)_x,
$$

where $(-\Delta h)_x := \sum_{y \sim x} (h_x - h_y)$. For $p \in \mathbb{T}_L^* \setminus \{0\}$, where $\mathbb{T}_L^* := (\frac{2\pi}{L} \mathbb{Z})^3 \cap (-\pi, \pi]^3$, set $E(p) := 2 \sum_{j=1}^3 (1 - \cos p_j) = 4 \sum_{j=1}^3 \sin^2(p_j/2) > 0$. Applying the inequality to $h_x = \cos(p \cdot x)$ and $h_x = \sin(p \cdot x)$ (both satisfying $(-\Delta h)_x = E(p) h_x$) and summing gives $\beta^2 E(p)^2 L^3 \widehat F_{L, \beta}(p) \le \beta L^3 E(p)$, where $\widehat F_{L, \beta}(p) := \sum_{z \in \mathbb{T}_L} e^{i p \cdot z} \langle \sigma_0 \sigma_z \rangle_{\mathbb{T}_L, \beta}$. Thus

$$
\widehat F_{L, \beta}(p) \le \frac{1}{\beta E(p)} \qquad (p \in \mathbb{T}_L^* \setminus \{0\}).
\tag{2.5}
$$

Now set $\beta = \beta_c$, fix an integer $r \ge 1$, and take even $L = 2M > 4r + 4$. Put $\Lambda_r := [-r, r]^3 \cap \mathbb{Z}^3$ and $D_r(p) := \sum_{x \in \Lambda_r} e^{-i p \cdot x}$. Deleting the edges of $\mathbb{T}_L$ outside $\Lambda_{M-1}$ gives $\langle \sigma_x \sigma_y \rangle_{\Lambda_{M-1}, \beta_c} \le \langle \sigma_x \sigma_y \rangle_{\mathbb{T}_L, \beta_c}$ for $x, y \in \Lambda_r$ by Lemma 2.1(1). By discrete Fourier inversion,

$$
\sum_{x, y \in \Lambda_r} \langle \sigma_x \sigma_y \rangle_{\Lambda_{M-1}, \beta_c}
\le \frac{1}{L^3} \sum_{p \in \mathbb{T}_L^*} |D_r(p)|^2 \widehat F_{L, \beta_c}(p).
$$

For the $p = 0$ term, fix $K \ge 1$ and take $L > 4K + 4$. Whenever the torus $\ell^\infty$-distance between $0$ and $z \in \mathbb{T}_L$ is at least $2K + 2$, the boxes $\Lambda_K(0)$ and $\Lambda_K(z)$ (where $\Lambda_K(z) := z + \Lambda_K$, viewed in $\mathbb{T}_L$) are disjoint with no edge between them; coupling all vertices of $\mathbb{T}_L \setminus (\Lambda_K(0) \cup \Lambda_K(z))$ to a ghost spin $g$ with strength $h \to \infty$ gives, by Lemma 2.1(1) and spin-flip symmetry, $\langle \sigma_0 \sigma_z \rangle_{\mathbb{T}_L, \beta_c} \le \langle \sigma_0 \rangle_{\Lambda_K, \beta_c}^+ \langle \sigma_z \rangle_{\Lambda_K(z), \beta_c}^+ = (\langle \sigma_0 \rangle_{\Lambda_K, \beta_c}^+)^2$. The remaining at most $(4K + 3)^3$ sites contribute at most $(4K + 3)^3 / L^3$. Letting $L \to \infty$ and then $K \to \infty$ yields $\lim_{L \to \infty} L^{-3} \widehat F_{L, \beta_c}(0) = 0$ since $m^*(\beta_c) = 0$ by [ADCS15, Theorem 1.2 and Corollary 1.5].

For $p \in \mathbb{T}_L^* \setminus \{0\}$, concavity of $\sin$ on $[0, \pi/2]$ gives $|\sin(p_j/2)| \ge |p_j|/\pi$, hence $E(p) \ge \frac{4}{\pi^2} |p|^2$. Split the sum at $|p| = 1/r$:
- For $0 < |p| \le 1/r$, write $p = \frac{2\pi}{L} k$ with $k \in \mathbb{Z}^3 \setminus \{0\}$ and $|k| \le K_0 := \frac{L}{2\pi r}$. Then $E(p) \ge \frac{16}{L^2} |k|^2$ and $|D_r(p)| \le (2r+1)^3$. For every $u \in k + [-\frac{1}{2}, \frac{1}{2}]^3$, $|u| \le |k| + \frac{\sqrt{3}}{2} \le 2|k|$, so $|k|^{-2} \le 4 |u|^{-2}$. Integrating over these essentially disjoint unit cubes inside $\{|u| \le K_0 + 1\}$ gives $\sum_{0 < |k| \le K_0} |k|^{-2} \le 4 \int_{|u| \le K_0 + 1} |u|^{-2}\,du = 16\pi (K_0 + 1)$. Hence this part is at most $\frac{(2r+1)^6}{\beta_c} \frac{\pi(K_0 + 1)}{L} = \frac{(2r+1)^6}{\beta_c}\bigl(\frac{1}{2r} + \frac{\pi}{L}\bigr)$.
- For $|p| > 1/r$, $E(p) \ge \frac{4}{\pi^2 r^2}$, and discrete Parseval $L^{-3} \sum_{p \in \mathbb{T}_L^*} |D_r(p)|^2 = |\Lambda_r| = (2r+1)^3$ bounds this part by $\frac{\pi^2 r^2}{4 \beta_c} (2r+1)^3$.

Letting $L \to \infty$ gives $\sum_{x, y \in \Lambda_r} G_{\beta_c}(x - y) \le \frac{(2r+1)^6}{\beta_c} \bigl(\frac{1}{2r} + \frac{\pi^2 r^2}{4(2r+1)^3}\bigr)$. Since $(2r+1)^3 \ge 8 r^3$ and $\pi^2 < (22/7)^2 < 10$, we have $\frac{1}{2} + \frac{\pi^2}{32} < 1$. On the other hand, for all $x, y \in \Lambda_r$, $\|x - y\|_1 \le 6r$, so (2.3) gives $G_{\beta_c}(x - y) \ge G_{\beta_c}(6r e_1)$. Dividing by $(2r+1)^6$ and using $\beta_c \ge 1/6$ (Lemma 2.2(3)) yields $G_{\beta_c}(6r e_1) \le \frac{1}{\beta_c r} \le \frac{6}{r}$. For $m \ge 6$, put $r := \lfloor m/6 \rfloor \ge 1$; then $m \le 6r + 5 \le 11r$, so $G_{\beta_c}(m e_1) \le G_{\beta_c}(6r e_1) \le \frac{6}{r} \le \frac{66}{m}$. For $1 \le m \le 5$, $G_{\beta_c}(m e_1) \le 1 \le \frac{66}{m}$ (cf. [DCP25, Eq. (1.6)]). $\square$

---

## 3. Signed Hadamard $H_4$ Folding and Four-Color Parity Surgery

### 3.1. General $\mathbb{Z}_2^2$ folding and $\tau$-filtered positivity

Let $(V, E)$ be a finite simple graph with $\Gamma$-invariant couplings $J_e \ge 0$, where $\Gamma = \{1, \gamma_1, \gamma_2, \gamma_1 \gamma_2\} \cong \mathbb{Z}_2^2$ acts on $(V, E)$ by graph automorphisms ($\gamma_1^2 = \gamma_2^2 = \mathrm{id}$, $\gamma_1 \gamma_2 = \gamma_2 \gamma_1$). We call a subset $V_+ \subset V$ a *separating fundamental domain* for $\Gamma$ if $V_+$ contains exactly one vertex from each $\Gamma$-orbit and every edge $e \in E$ is either (i) in the $\Gamma$-orbit of an edge $\{x, y\} \in E(V_+)$ (with distinct $x, y \in V_+$), or (ii) an intra-orbit edge $\{g x, h x\}$ for some $x \in V_+$ and $g, h \in \Gamma$ with $g x \ne h x$.

For each $x \in V_+$, write $(\sigma_{00}(x), \sigma_{01}(x), \sigma_{10}(x), \sigma_{11}(x)) := (\sigma_x, \sigma_{\gamma_2 x}, \sigma_{\gamma_1 x}, \sigma_{\gamma_1 \gamma_2 x})$, define $u(x) = (u_0(x), u_1(x), u_2(x), u_3(x))^T$ by (1.2), set $\tau_x := (|u_0(x)|, |u_1(x)|, |u_2(x)|, |u_3(x)|)$, and define the three mirror overlaps

$$
R_1(x) := \sigma_{00}\sigma_{10} + \sigma_{01}\sigma_{11}, \qquad
R_2(x) := \sigma_{00}\sigma_{01} + \sigma_{10}\sigma_{11}, \qquad
R_{12}(x) := \sigma_{00}\sigma_{11} + \sigma_{01}\sigma_{10}.
\tag{3.1}
$$

Write $\mathbf{e}_0, \mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3$ for the standard basis of $\mathbb{Z}^4$, and define the $\mathbb{F}_2$-linear charge map $\chi : \mathbb{F}_2^4 \to \mathbb{F}_2^3$ by

$$
\chi(n_0, n_1, n_2, n_3) := (n_0 + n_1 + n_2 + n_3,\; n_1 + n_3,\; n_2 + n_3) \bmod 2.
\tag{3.2}
$$

**Theorem 3.1 ($\mathbb{Z}_2^2$ signed Hadamard $H_4$ folding and $\tau$-filtered positivity).**
*Let $(V, E, J)$ be a finite zero-field Ising ferromagnet with a separating fundamental domain $V_+$ for $\Gamma = \{1, \gamma_1, \gamma_2, \gamma_1 \gamma_2\}$.*
1. *(Orbit types and overlaps.) At every $x \in V_+$, $\tau_x$ and $(R_1(x), R_2(x), R_{12}(x))$ determine each other uniquely via*

$$
\begin{aligned}
2 u_0^2 &= 2 + R_1 + R_2 + R_{12}, & 2 u_1^2 &= 2 - R_1 + R_2 - R_{12}, \\
2 u_2^2 &= 2 + R_1 - R_2 - R_{12}, & 2 u_3^2 &= 2 - R_1 - R_2 + R_{12},
\end{aligned}
\tag{3.3}
$$

   *and $\tau_x \in \{2\mathbf{e}_0, 2\mathbf{e}_1, 2\mathbf{e}_2, 2\mathbf{e}_3, (1, 1, 1, 1)\}$ (with $\sum_{i=0}^3 \tau_{x, i}^2 = 4$). More precisely, the admissible set $\mathcal{T}_x$ of values of $\tau_x$ is: all five types if $\mathrm{Stab}_\Gamma(x) = \{1\}$; $\{2\mathbf{e}_0, 2\mathbf{e}_2\}$ if $\mathrm{Stab}_\Gamma(x) = \{1, \gamma_1\}$; $\{2\mathbf{e}_0, 2\mathbf{e}_1\}$ if $\mathrm{Stab}_\Gamma(x) = \{1, \gamma_2\}$; $\{2\mathbf{e}_0, 2\mathbf{e}_3\}$ if $\mathrm{Stab}_\Gamma(x) = \{1, \gamma_1\gamma_2\}$; and $\{2\mathbf{e}_0\}$ if $\mathrm{Stab}_\Gamma(x) = \Gamma$. Writing $u_i(x) = \tau_{x, i} \varepsilon_{x, i}$ with $\varepsilon_{x, i} \in \{-1, 1\}$ when $\tau_{x, i} > 0$, the orbit configurations realizing $\tau_x = 2\mathbf{e}_b$ are the $2$ choices $\varepsilon_{x, b} \in \{-1, 1\}$, and those realizing $\tau_x = (1, 1, 1, 1)$ are the $8$ choices $\varepsilon_x \in \{-1, 1\}^4$ satisfying $\varepsilon_{x, 0} \varepsilon_{x, 1} \varepsilon_{x, 2} \varepsilon_{x, 3} = +1$.*
2. *(Folded Hamiltonian and four-color high-temperature expansion.) For each $e = \{x, y\} \in E(V_+)$, let $m(e) := |\Gamma \cdot e| \in \{1, 2, 4\}$ and $K_e := \frac{m(e)}{4} J_e \ge 0$. Then*

$$
\sum_{e' \in E} J_{e'} \sigma_{e'} = H_{\mathrm{intra}}(\tau) + \sum_{e = \{x, y\} \in E(V_+)} K_e \sum_{i=0}^3 u_i(x) u_i(y),
\tag{3.4}
$$

   *where $H_{\mathrm{intra}}(\tau)$ depends only on $\tau = (\tau_x)_{x \in V_+}$ (and vanishes when there are no intra-orbit edges). Setting $J_{e, i}(\tau) := K_e \tau_{x, i} \tau_{y, i}$ and $\mu(\tau_x) := 8$ if $\tau_x = (1, 1, 1, 1)$ and $2$ otherwise, for any exponent array $a = (a_{x, i})_{x \in V_+,\, i \in \{0,1,2,3\}} \in \mathbb{Z}_{\ge 0}^{V_+ \times \{0,1,2,3\}}$ and any fixed $\tau \in \prod_{x \in V_+} \mathcal{T}_x$,*

$$
\sum_{\sigma : \tau(\sigma) = \tau} \left(\prod_{x, i} u_i(x)^{a_{x, i}}\right) e^{\sum_{e' \in E} J_{e'} \sigma_{e'}}
= e^{H_{\mathrm{intra}}(\tau)} \left(\prod_{x \in V_+} \mu(\tau_x)\right) \left(\prod_{x, i} \tau_{x, i}^{a_{x, i}}\right)
\sum_{\eta \in \mathcal{E}(\tau, a)} \prod_{e \in E(V_+)} \prod_{i=0}^3 \cosh J_{e, i}(\tau) \, (\tanh J_{e, i}(\tau))^{\eta_{e, i}},
\tag{3.5}
$$

   *where (with $0^0 := 1$) $\mathcal{E}(\tau, a)$ is the set of binary arrays $\eta : E(V_+) \times \{0, 1, 2, 3\} \to \{0, 1\}$ such that: (a) $\eta_{e, i} = 1$ implies $\tau_{x, i} > 0$ and $\tau_{y, i} > 0$ for $e = \{x, y\}$; and (b) at every $x \in V_+$, the parity vector $d_x \in \mathbb{F}_2^4$ with $d_{x, i} := (a_{x, i} + \sum_{e \ni x} \eta_{e, i}) \bmod 2$ satisfies $d_x = (0, 0, 0, 0)$ when $\tau_x = 2\mathbf{e}_b$, and $d_x \in \{(0, 0, 0, 0), (1, 1, 1, 1)\}$ when $\tau_x = (1, 1, 1, 1)$.*
3. *($\tau$-filtered positivity.) Every summand in (3.5) is nonnegative. Consequently, for every bounded measurable function $F(\tau) \ge 0$ and every exponent array $a$,*

$$
\left\langle F(\tau) \prod_{x \in V_+} \prod_{i=0}^3 u_i(x)^{a_{x, i}} \right\rangle \ge 0.
\tag{3.6}
$$

   *In particular, (3.6) holds (and passes to the infinite-volume limit $\langle \cdot \rangle_\beta$ for all $\beta \ge 0$ whenever $F$ depends on finitely many orbits) in the following four cases:*
   - *(a) Site-centered quadrant on $\Lambda_L = [-L, L]^3 \cap \mathbb{Z}^3$: $\gamma_1 = \rho_1$, $\gamma_2 = \rho_2$, $V_+ = \{0, \dots, L\}^2 \times \{-L, \dots, L\}$, $H_{\mathrm{intra}} = 0$, $m(\{x, y\}) = \max(|\Gamma x|, |\Gamma y|)$.*
   - *(b) Bond-centered quadrant on $\Lambda_L' = ([-(L-1), L]^2 \times [-L, L]) \cap \mathbb{Z}^3$: $\gamma_1(x) = (1 - x_1, x_2, x_3)$, $\gamma_2(x) = (x_1, 1 - x_2, x_3)$, $V_+ = \{1, \dots, L\}^2 \times \{-L, \dots, L\}$, $K_e = \beta$, and $H_{\mathrm{intra}}(\tau) = \beta \sum_{x \in V_+,\, x_1 = 1} R_1(x) + \beta \sum_{x \in V_+,\, x_2 = 1} R_2(x)$.*
   - *(c) Two-copy plus one-plane on $\{0, 1\} \times \Lambda_L$ (two independent copies $\sigma, \tilde\sigma$): $\gamma_1$ swaps the two copies, $\gamma_2 = \rho_1$ acts on both copies, $V_+ = \{0\} \times (\{0, \dots, L\} \times \{-L, \dots, L\}^2)$, $H_{\mathrm{intra}} = 0$.*
   - *(d) Four independent copies on $\{0, 1\}^2 \times \Lambda_L$: $\gamma_1$ flips the first replica bit (swapping $(00 \leftrightarrow 10, 01 \leftrightarrow 11)$), $\gamma_2$ flips the second replica bit (swapping $(00 \leftrightarrow 01, 10 \leftrightarrow 11)$), $V_+ = \{(0, 0)\} \times \Lambda_L$, $K_e = \beta$, $H_{\mathrm{intra}} = 0$.*

*Proof.* (1) Direct expansion of $4 u_i^2$ from (1.2) using $\sigma_{ab}^2 = 1$ yields (3.3); inverting gives $2 R_1 = u_0^2 - u_1^2 + u_2^2 - u_3^2$, $2 R_2 = u_0^2 + u_1^2 - u_2^2 - u_3^2$, and $2 R_{12} = u_0^2 - u_1^2 - u_2^2 + u_3^2$, and summing gives $\sum_i u_i^2 = 4$. Since $H_4$ is invertible ($H_4^T H_4 = I_4$), the $16$ vectors $s \in \{-1, 1\}^4$ map bijectively to $16$ vectors $u = H_4 s$. The $8$ vectors $s$ with $s_{00} s_{01} s_{10} s_{11} = +1$ are precisely $\pm 2$ times the four rows of $H_4$, giving $u = \pm 2 \mathbf{e}_b$ ($b \in \{0, 1, 2, 3\}$). The $8$ vectors $s$ with $s_{00} s_{01} s_{10} s_{11} = -1$ have either one or three entries equal to $-1$, so each entry of $2 u = 2 H_4 s$ is $\pm 2$, i.e., $u \in \{-1, 1\}^4$. Checking the four vectors with a single $-1$: $(-1,1,1,1) \mapsto (1,-1,-1,1)$, $(1,-1,1,1) \mapsto (1,-1,1,-1)$, $(1,1,-1,1) \mapsto (1,1,-1,-1)$, and $(1,1,1,-1) \mapsto (1,1,1,1)$, each having $u_0 u_1 u_2 u_3 = +1$; negating $s$ negates all four $u_i$ and preserves the product $+1$. Since $|\{\varepsilon \in \{-1, 1\}^4 : \varepsilon_0 \varepsilon_1 \varepsilon_2 \varepsilon_3 = 1\}| = 8$, this is a bijection (cf. [Leb74, Per75, EMN76]). For the four nontrivial subgroups of $\Gamma$, the stabilizer constraint equates the corresponding entries of $s$: $\gamma_1 x = x$ gives $s_{00} = s_{10}, s_{01} = s_{11}$, so $u = (s_{00} + s_{01}, 0, s_{00} - s_{01}, 0)$; $\gamma_2 x = x$ gives $u = (s_{00} + s_{10}, s_{00} - s_{10}, 0, 0)$; $\gamma_1 \gamma_2 x = x$ gives $u = (s_{00} + s_{01}, 0, 0, s_{01} - s_{00})$; and $\mathrm{Stab}_\Gamma(x) = \Gamma$ gives $u = (2 s_{00}, 0, 0, 0)$. In each case, the $2$ choices of the single active sign correspond bijectively to the orbit configurations with that $\tau_x$.

(2) Because $V_+$ is a separating fundamental domain, the $\Gamma$-orbits of edges in $E(V_+)$ are pairwise disjoint (if $g\{x, y\} = \{x', y'\}$ with $x, y, x', y' \in V_+$, then $\{x, y\} = \{x', y'\}$ since $V_+$ meets each vertex orbit once). For $e = \{x, y\} \in E(V_+)$, each edge in $\Gamma \cdot e$ appears $|\mathrm{Stab}_\Gamma(e)| = 4 / m(e)$ times as $g$ ranges over $\Gamma$. By orthogonality $H_4^T H_4 = I_4$,

$$
\sum_{e' \in \Gamma \cdot e} \sigma_{e'}
= \frac{m(e)}{4} \sum_{g \in \Gamma} \sigma_{g x} \sigma_{g y}
= \frac{m(e)}{4} \sum_{i=0}^3 u_i(x) u_i(y).
$$

For an intra-orbit edge $e = \{x, \gamma x\}$ with $\gamma \in \{\gamma_1, \gamma_2, \gamma_1 \gamma_2\}$, similarly $\sum_{e' \in \Gamma \cdot e} \sigma_{e'} = \frac{|\Gamma \cdot e|}{4} \sum_{g \in \Gamma} \sigma_{g x} \sigma_{g \gamma x}$, and $\sum_{g \in \Gamma} \sigma_{g x} \sigma_{g \gamma x}$ equals $2 R_1(x)$, $2 R_2(x)$, or $2 R_{12}(x)$, which is a function of $\tau_x$ by (1). This proves (3.4).

At fixed $\tau$, if $a_{x, i} > 0$ for some $(x, i)$ with $\tau_{x, i} = 0$, both sides of (3.5) vanish. Otherwise, for each $e = \{x, y\} \in E(V_+)$ and $i \in \{0, 1, 2, 3\}$: if $\tau_{x, i} \tau_{y, i} = 0$, then $J_{e, i}(\tau) = 0$ and $\exp(K_e u_i(x) u_i(y)) = 1$, forcing $\eta_{e, i} = 0$; if $\tau_{x, i} \tau_{y, i} > 0$, then $\varepsilon_{x, i} \varepsilon_{y, i} \in \{-1, 1\}$, so $\exp(K_e u_i(x) u_i(y)) = \cosh J_{e, i}(\tau) \sum_{\eta_{e, i} \in \{0, 1\}} (\tanh J_{e, i}(\tau))^{\eta_{e, i}} (\varepsilon_{x, i} \varepsilon_{y, i})^{\eta_{e, i}}$. Expanding the product over all $(e, i)$, the sum over the independent orbit-sign vectors $\varepsilon_x$ factors over $x \in V_+$. When $\tau_x = 2\mathbf{e}_b$, $\sum_{\varepsilon_{x, b} \in \{-1, 1\}} \varepsilon_{x, b}^{d_{x, b}} = 2 \mathbf{1}_{d_{x, b} = 0}$ (and $d_{x, i} = 0$ for $i \ne b$). When $\tau_x = (1, 1, 1, 1)$,

$$
\sum_{\substack{\varepsilon \in \{-1, 1\}^4 \\ \varepsilon_0 \varepsilon_1 \varepsilon_2 \varepsilon_3 = 1}} \prod_{i=0}^3 \varepsilon_i^{d_{x, i}}
= \frac{1}{2} \sum_{\varepsilon \in \{-1, 1\}^4} (1 + \varepsilon_0 \varepsilon_1 \varepsilon_2 \varepsilon_3) \prod_{i=0}^3 \varepsilon_i^{d_{x, i}}
= 8 \, \mathbf{1}_{d_x \in \{(0, 0, 0, 0), (1, 1, 1, 1)\}}.
$$

This proves (3.5).

(3) Since $J_{e, i}(\tau) \ge 0$, we have $\cosh J_{e, i}(\tau) \ge 1$ and $\tanh J_{e, i}(\tau) \ge 0$, so (3.6) follows by multiplying (3.5) by $F(\tau) / Z$ and summing over $\tau$. For (a), no nearest-neighbor edge of $\Lambda_L$ changes the sign of $x_1$ or $x_2$ directly (since $|1 - (-1)| = 2$), so every edge has a $\Gamma$-image in $E(V_+)$ and there are no intra-orbit edges; also no nearest-neighbor edge joins $\{x_1 = 0, x_2 \ge 1\}$ to $\{x_1 \ge 1, x_2 = 0\}$, so $\mathrm{Stab}_\Gamma(x)$ and $\mathrm{Stab}_\Gamma(y)$ are nested and $m(\{x, y\}) = \max(|\Gamma x|, |\Gamma y|)$. For (b), every vertex has trivial stabilizer; edges not crossing $\{x_1 = \frac{1}{2}\}$ or $\{x_2 = \frac{1}{2}\}$ lie in $\Gamma \cdot E(V_+)$, while the crossing edges are $\{x, \gamma_1 x\}$ and $\{\gamma_2 x, \gamma_1 \gamma_2 x\}$ for $x_1 = 1$ (summing to $R_1(x)$) and $\{x, \gamma_2 x\}$ and $\{\gamma_1 x, \gamma_1 \gamma_2 x\}$ for $x_2 = 1$ (summing to $R_2(x)$). Cases (c) and (d) have no edges between distinct replicas, and in (c) no edge skips $\{x_1 = 0\}$. Passing to $L \to \infty$ preserves (3.6) by Lemma 2.1(2) (and independence of replicas in (c)–(d)). $\square$

In case (a), define $\mathbb{Z}_+^3 := \{0, 1, 2, \dots\}^2 \times \mathbb{Z}$ (the same formulas hold in case (b) with quotient domain $\{1, 2, \dots\}^2 \times \mathbb{Z}$ and $\rho_1, \rho_2$ replaced by the bond-centered reflections $\gamma_1, \gamma_2$). For any $x \in \mathbb{Z}_+^3$, direct inspection of (1.2) shows that $S u_i(x) = -u_i(x)$, $\rho_1 u_i(x) = (-1)^{\mathbf{1}_{i \in \{1, 3\}}} u_i(x)$, $\rho_2 u_i(x) = (-1)^{\mathbf{1}_{i \in \{2, 3\}}} u_i(x)$, $\rho_3 u_i(x) = u_i(\rho_3 x)$, and—because $\rho_{12}$ maps $(x, \rho_2 x, \rho_1 x, \rho_1 \rho_2 x)$ to $(\rho_{12} x, \rho_1 \rho_{12} x, \rho_2 \rho_{12} x, \rho_1 \rho_2 \rho_{12} x)$, swapping indices $01 \leftrightarrow 10$—

$$
\rho_{12} u_0(x) = u_0(\rho_{12} x), \quad
\rho_{12} u_1(x) = u_2(\rho_{12} x), \quad
\rho_{12} u_2(x) = u_1(\rho_{12} x), \quad
\rho_{12} u_3(x) = u_3(\rho_{12} x).
\tag{3.7}
$$

Thus a monomial $u_A := \prod_{x \in \mathbb{Z}_+^3} \prod_{i=0}^3 u_i(x)^{a_{x, i}}$ has $\mathbb{F}_2^3$-charge $\chi(\sum_x a_x \bmod 2)$, and $\ker \chi = \{(0, 0, 0, 0), (1, 1, 1, 1)\}$. Moreover, both $\rho_3$ and $\rho_{12}$ map every $u$-monomial to a $u$-monomial with coefficient $+1$, and preserve the charges $(0, 1, 1)$ and $(1, 1, 1)$ (as well as $(0, 0, 0)$ and $(1, 0, 0)$).

**Corollary 3.2 (Scale-free lattice symmetry averaging).**
*For every $\beta \ge 0$, every $R \in \mathbb{Z}$, and every site-centered (or bond-centered) $u$-monomial $u_A$, put $\tilde u_A := \frac{1}{2}(1 + \rho_{12}) u_A$ and $\bar u_A := \frac{1}{4}(1 + \rho_3)(1 + \rho_{12}) u_A$. Then*

$$
\langle u_A \, \tau_{R e_3} \rho_3 u_A \rangle_\beta \le 2 \langle \tilde u_A \, \tau_{R e_3} \rho_3 \tilde u_A \rangle_\beta \le 8 \langle \bar u_A \, \tau_{R e_3} \bar u_A \rangle_\beta,
\qquad
\langle u_A \, \tau_{R e_3} u_A \rangle_\beta \le 4 \langle \bar u_A \, \tau_{R e_3} \bar u_A \rangle_\beta.
\tag{3.8}
$$

*Proof.* Write $G := \{1, \rho_3, \rho_{12}, \rho_3 \rho_{12}\}$. Since $\tau_{R e_3}$ and every $g \in G$ map $u$-monomials to $u$-monomials with coefficient $+1$, Theorem 3.1(3) gives $\langle g u_A \, \tau_{R e_3} h u_A \rangle_\beta \ge 0$ for all $g, h \in G$. Because $\rho_{12}$ commutes with $\tau_{R e_3}$ and $\rho_3$ and preserves $\langle \cdot \rangle_\beta$, we have $4 \langle \tilde u_A \, \tau_{R e_3} \rho_3 \tilde u_A \rangle_\beta = 2 \langle u_A \, \tau_{R e_3} \rho_3 u_A \rangle_\beta + 2 \langle u_A \, \tau_{R e_3} \rho_3 \rho_{12} u_A \rangle_\beta \ge 2 \langle u_A \, \tau_{R e_3} \rho_3 u_A \rangle_\beta$. Since $\bar u_A = \frac{1}{2}(\tilde u_A + \rho_3 \tilde u_A)$, expanding $4 \langle \bar u_A \, \tau_{R e_3} \bar u_A \rangle_\beta$ gives four nonnegative terms, one of which is $\langle \tilde u_A \, \tau_{R e_3} \rho_3 \tilde u_A \rangle_\beta$ (note that $\rho_3$ does not commute with $\tau_{R e_3}$, so the factor is $4$, giving $2 \times 4 = 8$ overall), and two of which are $\langle \tilde u_A \, \tau_{R e_3} \tilde u_A \rangle_\beta$ and $\langle \rho_3 \tilde u_A \, \tau_{R e_3} \rho_3 \tilde u_A \rangle_\beta = \langle \tilde u_A \, \tau_{-R e_3} \tilde u_A \rangle_\beta = \langle \tilde u_A \, \tau_{R e_3} \tilde u_A \rangle_\beta$ (by $\rho_3$- and translation invariance). Combining with $\langle u_A \, \tau_{R e_3} u_A \rangle_\beta \le 2 \langle \tilde u_A \, \tau_{R e_3} \tilde u_A \rangle_\beta$ gives the second inequality. $\square$

### 3.2. Canonical-probe domination by four-color parity surgery

Fix $p := (1, 1, 0) \in \mathbb{Z}_+^3$ and, for each nonzero charge $q \in \mathbb{F}_2^3 \setminus \{(0, 0, 0)\}$, define the site-centered canonical probe $u_q(p)$ by

$$
\begin{aligned}
u_{(1,0,0)}(p) &:= u_0(p), & u_{(1,1,0)}(p) &:= u_1(p), & u_{(1,0,1)}(p) &:= u_2(p), & u_{(1,1,1)}(p) &:= u_3(p), \\
u_{(0,1,0)}(p) &:= u_0(p) u_1(p), & u_{(0,0,1)}(p) &:= u_0(p) u_2(p), & u_{(0,1,1)}(p) &:= u_1(p) u_2(p).
\end{aligned}
\tag{3.9}
$$

Direct expansion from (1.2) using $\sigma_z^2 = 1$ gives

$$
T_{12}^{\mathrm{lat}} := u_1(p) u_2(p) = u_0(p) u_3(p) = \frac{1}{2}\bigl(\sigma_{(1,-1,0)} \sigma_{(-1,1,0)} - \sigma_{(1,1,0)} \sigma_{(-1,-1,0)}\bigr),
\tag{3.10}
$$

and

$$
u_0(p) u_1(p) = \frac{1}{2}\bigl(\sigma_{(1,1,0)} \sigma_{(1,-1,0)} - \sigma_{(-1,1,0)} \sigma_{(-1,-1,0)}\bigr) = \frac{1}{2}(\tau_{e_1} F_2 - \tau_{-e_1} F_2),
\qquad F_2 := \sigma_{e_2} \sigma_{-e_2}.
\tag{3.11}
$$

**Theorem 3.3 (Canonical-probe domination).**
*Let $\beta > 0$, let $s \ge 1$ be an integer, and set $s' := \max(s, 2)$. Put $Q_{s'}^+ := \{0, \dots, s'\}^2 \times \{-s', \dots, s'\}$, $Q_{s'}^\circ := \{1, \dots, s'\}^2 \times \{-s', \dots, s'\}$, and define*

$$
K(s, \beta) := 2 \cdot 5^{(2s+1)^3 + (s')^2(2s'+1)} \cdot 16^{2s'(s'+1)(3s'+2)} \left(\frac{e^\beta}{\tanh \beta}\right)^{8(s'+1)^2(3s'+2)},
\qquad C(s, \beta) := K(s, \beta)^2.
\tag{3.12}
$$

*Then for every $q \in \mathbb{F}_2^3 \setminus \{(0, 0, 0)\}$, every integer $R \ge 2s' + 2$, and all real observables $V, W$ supported in $Q_s$ of charge $q$,*

$$
\bigl|\langle V \, \tau_{R e_3} W \rangle_\beta\bigr|
\le C(s, \beta) \|V\|_\infty \|W\|_\infty \, \langle u_q(p) \, \tau_{R e_3} u_q(p) \rangle_\beta.
\tag{3.13}
$$

*Proof.* First expand $V = \sum_{I \subset Q_s} \widehat V(I) \sigma_I$, where $\widehat V(I) = 2^{-|Q_s|} \sum_{\sigma \in \{-1, 1\}^{Q_s}} V(\sigma) \sigma_I$ satisfies $|\widehat V(I)| \le \|V\|_\infty$. By (1.2) and $H_4^T H_4 = I_4$, every spin $\sigma_z$ ($z \in Q_s$) is of the form $\frac{1}{2} \sum_{i=0}^3 \epsilon_{z, i} u_i(x)$ with $\epsilon_{z, i} \in \{-1, 1\}$ and $x = (|z_1|, |z_2|, z_3) \in Q_s^+ \subset Q_{s'}^+$. Substituting into each $\sigma_I$ produces $4^{|I|}$ monomials $u_A$ of total degree $|A| = |I|$ and coefficient $\pm 2^{-|I|}$. Collecting terms gives $V = \sum_A c_A u_A$ with

$$
\sum_A |c_A| 2^{|A|} \le \sum_{I \subset Q_s} |\widehat V(I)| \cdot 4^{|I|} \cdot 2^{-|I|} \cdot 2^{|I|} \le \|V\|_\infty \sum_{I \subset Q_s} 4^{|I|} = 5^{(2s+1)^3} \|V\|_\infty.
$$

Applying the charge-$q$ averaging projector $P_q := \frac{1}{8} \sum_{(b_0, b_1, b_2) \in \{0, 1\}^3} (-1)^{b \cdot q} S^{b_0} \rho_1^{b_1} \rho_2^{b_2}$ leaves $V$ unchanged and retains precisely the monomials $u_A$ of charge $q$. Expand $W = \sum_B d_B u_B$ identically. By Theorem 3.1(3)(a), $\langle u_A \, \tau_{R e_3} u_B \rangle_\beta \ge 0$, so it suffices to show that on every finite box $\Lambda_L = [-L, L]^3 \cap \mathbb{Z}^3$ with $L > R + s' + 1$, for every pair of monomials $u_A, u_B$ supported in $Q_{s'}^+$ of charge $q$,

$$
\langle u_A \, \tau_{R e_3} u_B \rangle_{\Lambda_L, \beta}
\le 2^{|A| + |B|} K_0(s', \beta)^2 \, \langle u_q(p) \, \tau_{R e_3} u_q(p) \rangle_{\Lambda_L, \beta},
\tag{3.14}
$$

where $K_0(s', \beta) := 5^{-(2s+1)^3} K(s, \beta)$, and then let $L \to \infty$.

Write $V_+ := \{0, \dots, L\}^2 \times \{-L, \dots, L\}$, $B_1 := Q_{s'}^+$, and $B_2 := Q_{s'}^+ + R e_3$. For $B \subset V_+$, let $E(B)$ be the set of edges of $E(V_+)$ with both endpoints in $B$, and $\partial E(B)$ the set of edges of $E(V_+)$ with one endpoint in $B$ and one in $V_+ \setminus B$. Counting directly gives $|Q_{s'}^\circ| = (s')^2 (2s' + 1)$, $|E(B_1)| = 2 s'(s'+1)(2s'+1) + 2 s'(s'+1)^2 = 2 s'(s'+1)(3s'+2)$, $|\partial E(B_1)| = 2(s'+1)(2s'+1) + 2(s'+1)^2 = 2(s'+1)(3s'+2)$, and hence $M_{s'} := |E(B_1)| + |\partial E(B_1)| = 2(s'+1)^2(3s'+2)$. Because $R \ge 2s' + 2$, every vertex in $B_1$ has $x_3 \le s'$ while every vertex in $B_2$ has $x_3 \ge R - s' \ge s' + 2$, so $B_1 \cap B_2 = \emptyset$ and $(E(B_1) \cup \partial E(B_1)) \cap (E(B_2) \cup \partial E(B_2)) = \emptyset$.

We prove the single-box replacement inside $B_1$ for an arbitrary fixed source $u_C$ supported in $V_+ \setminus B_1$ (namely $\langle u_A u_C \rangle_{\Lambda_L, \beta} \le 2^{|A|} K_0(s', \beta) \langle u_q(p) u_C \rangle_{\Lambda_L, \beta}$); applying it first to $B_1$ with $u_C = \tau_{R e_3} u_B$ and then to the translate $B_2$ with $u_C = u_q(p)$ yields (3.14).

Let $a$ and $c$ be the exponent arrays of $u_A$ and $u_C$, and let $a'$ be the exponent array of $u_q(p)$ (supported at $p = (1, 1, 0)$ with $\chi(a'_p) = q$). Fix a spanning tree $\mathcal{S}$ of the connected box $Q_{s'}^\circ$ rooted at $p$. Put $x_* := (1, 0, 0) \in B_1$. Because $s' \ge 2$, all five neighbors of $x_*$ in $V_+$—namely $(0,0,0)$, $(2,0,0)$, $(1,1,0)$, $(1,0,1)$, and $(1,0,-1)$—lie in $B_1$, so $x_*$ is incident to no edge of $\partial E(B_1)$. Likewise, among the axis vertices $\{(0, 0, z) : |z| \le s'\}$, only $(0, 0, \pm s')$ meet $\partial E(B_1)$ (via $\{(0, 0, \pm s'), (0, 0, \pm(s'+1))\}$).

Consider any pair $(\tau, \eta)$ with $\tau \in \prod_{x \in V_+} \mathcal{T}_x$, $\prod_{x, i} \tau_{x, i}^{a_{x, i} + c_{x, i}} > 0$, and $\eta \in \mathcal{E}(\tau, a + c)$ in (3.5). Define a modified pair $(\tau', \eta') = \Phi(\tau, \eta)$ as follows:
- Set $\tau'_x := (1, 1, 1, 1)$ for all $x \in Q_{s'}^\circ$, $\tau'_{x_*} := 2\mathbf{e}_0$, and $\tau'_x := \tau_x$ for all other $x \in V_+$ (including all of $V_+ \setminus B_1$, all axis sites, and all plane sites in $B_1 \setminus \{x_*\}$). Clearly $\tau'_x \in \mathcal{T}_x$ everywhere.
- Keep $\eta'_{e, i} := \eta_{e, i}$ for all $e \in E(V_+) \setminus E(B_1)$ (including all $e \in \partial E(B_1)$), and initialize $\eta'_{e, i} := 0$ for all $e \in E(B_1)$. Note that every $e = \{x, y\} \in \partial E(B_1)$ ($x \in B_1$, $y \notin B_1$) with $\eta_{e, i} = 1$ remains active under $\tau'$: if $x \in Q_{s'}^\circ$ then $\tau'_{x, i} = 1 > 0$ and $\tau'_{y, i} = \tau_{y, i} > 0$, while if $x \notin Q_{s'}^\circ$ then $x \ne x_*$ so $\tau'_x = \tau_x$ and $\tau'_y = \tau_y$.
- *Axis routing:* Let $r_\pm := \eta_{\{(0,0,\pm s'), (0,0,\pm(s'+1))\}, 0} \in \{0, 1\}$ (all other colors vanish on the axis since $\tau_{(0,0,z)} = 2\mathbf{e}_0$). Set $\eta'_{\{(0,0,z), (0,0,z-1)\}, 0} := r_+$ for $1 \le z \le s'$, $\eta'_{\{(0,0,z), (0,0,z+1)\}, 0} := r_-$ for $-s' \le z \le -1$, and set $\eta'_{\{(0,0,0), x_*\}, 0} = \eta'_{\{x_*, p\}, 0} := (r_+ + r_-) \bmod 2$. Color $0$ is active at every vertex along these edges, and every axis vertex as well as $x_*$ now has parity vector $(0, 0, 0, 0)$.
- *Plane routing:* For each $x = (0, x_2, z) \in B_1$ with $x_2 \ge 1$, let $b \in \{0, 2\}$ satisfy $\tau'_x = \tau_x = 2\mathbf{e}_b$, and set $\eta'_{\{x, x + e_1\}, b} := \sum_{e \in \partial E(B_1),\, e \ni x} \eta_{e, b} \bmod 2$. For each $x = (x_1, 0, z) \in B_1 \setminus \{x_*\}$ with $x_1 \ge 1$, let $b \in \{0, 1\}$ satisfy $\tau'_x = \tau_x = 2\mathbf{e}_b$, and set $\eta'_{\{x, x + e_2\}, b} := \sum_{e \in \partial E(B_1),\, e \ni x} \eta_{e, b} \bmod 2$. Since $x + e_1$ (resp. $x + e_2$) lies in $Q_{s'}^\circ$, color $b$ is active on each such edge, these edges are pairwise disjoint and disjoint from the axis-routing edges, and every plane vertex in $B_1 \setminus \{x_*\}$ now has parity vector $(0, 0, 0, 0)$.
- *Interior tree routing:* For each color $i \in \{0, 1, 2, 3\}$ independently, process the vertices $x \in Q_{s'}^\circ \setminus \{p\}$ in decreasing order of distance from $p$ in $\mathcal{S}$, and set $\eta'_{\{x, \mathrm{par}(x)\}, i} \in \{0, 1\}$ so that the total parity $d'_{x, i}$ (from $\partial E(B_1)$, the plane-routing edges, and $\mathcal{S}$) equals $0 \bmod 2$. All four colors are active on every edge of $\mathcal{S}$, and no edge of $\mathcal{S}$ meets $B_1 \setminus Q_{s'}^\circ$.

Let $d'$ denote the parity array of $\eta'$ with source $a' + c$. Every $x \in V_+ \setminus B_1$ has $d'_x = d_x$ and $\tau'_x = \tau_x$. Every $x \in B_1 \setminus \{p\}$ has $d'_x = (0, 0, 0, 0)$. Summing $d'_x$ and $d_x$ over $x \in B_1$ in $\mathbb{F}_2^4$ cancels all edges of $E(B_1)$ in pairs, giving

$$
d'_p = \sum_{x \in B_1} d'_x = a'_p + \sum_{e \in \partial E(B_1)} \eta_e = a'_p + \sum_{x \in B_1} a_x + \sum_{x \in B_1} d_x \pmod 2.
$$

Since $\eta \in \mathcal{E}(\tau, a + c)$, every $d_x$ lies in $\ker \chi = \{(0, 0, 0, 0), (1, 1, 1, 1)\}$. Because $\chi(a'_p) = q = \chi(\sum_{x \in B_1} a_x)$, we get $\chi(d'_p) = (0, 0, 0)$, so $d'_p \in \{(0, 0, 0, 0), (1, 1, 1, 1)\}$. As $\tau'_p = (1, 1, 1, 1)$, we have $\eta' \in \mathcal{E}(\tau', a' + c)$ and $\prod_i (\tau'_{p, i})^{a'_{p, i}} = 1$.

Finally, compare the weights $W(\tau, \eta; a + c)$ and $W(\tau', \eta'; a' + c)$ in (3.5) (here $H_{\mathrm{intra}} = 0$). All factors outside $B_1$ and $E(B_1) \cup \partial E(B_1)$ cancel identically. For $x \in B_1$, $\mu(\tau_x) \le \mu(\tau'_x)$ (since $\mu(\tau'_x) = 8$ on $Q_{s'}^\circ$ and $\mu(\tau'_{x_*}) = 2 = \mu(\tau_{x_*})$), and $\prod_{x \in B_1, i} \tau_{x, i}^{a_{x, i}} \le 2^{|A|}$. For every $e = \{x, y\} \in E(B_1) \cup \partial E(B_1)$, we have $K_e \le \beta$ and $\sum_{i=0}^3 \tau_{x, i} \tau_{y, i} \le 4$ by Cauchy–Schwarz (since $\sum_i \tau_{x, i}^2 = 4$), so $\prod_{i=0}^3 \cosh J_{e, i}(\tau) \le \exp(\sum_{i=0}^3 J_{e, i}(\tau)) \le e^{4\beta}$, while $\cosh J_{e, i}(\tau') \ge 1$. Moreover, whenever $\tau'_{x, i} > 0$ and $\tau'_{y, i} > 0$, the product $m(e) \tau'_{x, i} \tau'_{y, i}$ is at least $4$ (if either endpoint lies in $Q_{s'}^\circ$, then $m(e) = 4$ and $\tau'_{x, i}, \tau'_{y, i} \in \{1, 2\}$, giving $4$ or $8$, including interior–plane edges and interior–exterior boundary edges with $\tau'_{y, i} = 2$; otherwise both endpoints lie on the mirror planes or axis, giving $2 \cdot 2 \cdot 2 = 8$ for plane–plane or axis–plane and $1 \cdot 2 \cdot 2 = 4$ for axis–axis), so $J_{e, i}(\tau') \ge \beta$ and hence $(\tanh J_{e, i}(\tau'))^{\eta'_{e, i}} \ge \tanh \beta$ (while for $\eta'_{e, i} = 0$ the factor is $1 \ge \tanh \beta$ in all cases), and $(\tanh J_{e, i}(\tau))^{\eta_{e, i}} \le 1$. Thus

$$
\frac{W(\tau, \eta; a + c)}{W(\tau', \eta'; a' + c)} \le 2^{|A|} \left(\frac{e^\beta}{\tanh \beta}\right)^{4 M_{s'}}.
$$

Because $\Phi$ leaves $\tau$ unchanged outside $Q_{s'}^\circ \cup \{x_*\}$ and leaves $\eta$ unchanged outside $E(B_1)$, each fiber $\Phi^{-1}(\tau', \eta')$ has cardinality at most $2 \cdot 5^{|Q_{s'}^\circ|} \cdot 16^{|E(B_1)|}$. Summing over all contributing $(\tau, \eta)$ yields $\langle u_A u_C \rangle_{\Lambda_L, \beta} \le 2^{|A|} K_0(s', \beta) \langle u_q(p) u_C \rangle_{\Lambda_L, \beta}$, completing the proof. $\square$

---

## 4. Pure-Lattice Decay Bounds for Doubly Reflection-Odd Observables

### 4.1. Transverse second differences and the $\mathbb{Z}_2$-odd $O(R^{-5})$ bound

For a function $U : \mathbb{Z}^3 \to \mathbb{R}$ and $w \in \mathbb{Z}^3$, write $\Delta_w^2 U(x) := U(x + w) + U(x - w) - 2 U(x)$ for the central second difference (and, in Section 4.2, $\delta_w U(x) := U(x + w) - U(x)$ for the forward first difference, to avoid confusion).

**Lemma 4.1 (Explicit transverse second-difference bound).**
*Let $\beta \ge 0$, and let $F$ be a real local observable supported in $\{x \in \mathbb{Z}^3 : x_1 = x_3 = 0\}$. Put $U(x) := \langle F \, \tau_x F \rangle_\beta$ and $u_m := U(m e_3)$ for $m \ge 0$. Then $u_m \ge 0$ is nonincreasing in $m$, $|U(x)| \le u_{\max(|x_1|, |x_3|)}$ for all $x \in \mathbb{Z}^3$, and for every integer $R \ge 32$,*

$$
\bigl|\Delta_{2 e_1}^2 U(R e_3)\bigr| \le \frac{180}{R^2} \, u_{\lfloor R/5 \rfloor}.
\tag{4.1}
$$

*Proof.* Because $F$ is supported on the $x_2$-axis, every reflection $\vartheta_v$ with $v \in \{e_1, e_3, e_3 + e_1, e_3 - e_1\}$ fixes $F$ pointwise. Thus $U(m e_1) = U(m e_3) = u_m = ([F], T_{e_3}^m [F])_{e_3} \ge 0$ is nonincreasing by Lemma 2.1(4). For any $x \in \mathbb{Z}^3$, reflecting across $\{z_3 = x_3/2\}$ (resp. $\{z_1 = x_1/2\}$) gives $|U(x)| \le u_{|x_3|}$ (resp. $|U(x)| \le u_{|x_1|}$) by Cauchy–Schwarz, so $|U(x)| \le u_{\max(|x_1|, |x_3|)}$.

For $v \in \{e_3, e_3 + e_1, e_3 - e_1\}$ and $x \in \mathbb{Z} e_1 + \mathbb{Z} e_3$ with $\ell := x \cdot v$ satisfying $\ell - |v|^2 \ge 2$, set $a := \lfloor (\ell - |v|^2)/2 \rfloor$, $b := \lceil (\ell - |v|^2)/2 \rceil$, $q := b e_3$ (so $q \cdot v = b$ since $e_3 \cdot v = 1$), and $y := x - v + \vartheta_v q$ (so $y - \vartheta_v q = x - v$ and $y \cdot v = \ell - |v|^2 - b = a$). Put $j := \lfloor a / (2|v|^2) \rfloor$, $y' := y - j v$, and $q' := q - j v$. Assuming $j \ge 1$, both $y' \cdot v = a - j |v|^2 \ge a/2 > 0$ and $q' \cdot v = b - j |v|^2 \ge a/2 > 0$, so $\tau_{y'} F, \tau_{q'} F \in \mathcal{A}_v$. Since $([\tau_{y'} F], T_v^{2j + k} [\tau_{q'} F])_v = \langle \tau_{y' + j v} F \cdot \tau_{\vartheta_v q - k v} F \rangle_\beta = U(x + (k - 1) v)$ (using $U(-z) = U(z)$), we have

$$
\Delta_v^2 U(x) = \bigl([\tau_{y'} F], \, T_v^{2j} (I - T_v)^2 [\tau_{q'} F]\bigr)_v.
$$

For $t \in [0, 1]$ and $j \ge 1$, calculus gives $t^j (1 - t) \le \frac{j^j}{(j+1)^{j+1}} = \frac{1}{(j+1)(1 + 1/j)^j} \le \frac{1}{2j}$ (since $(1 + 1/j)^j \ge 2$ by Bernoulli's inequality), so $\|T_v^{2j}(I - T_v)^2\| \le \frac{1}{4 j^2}$ by the spectral theorem for $0 \le T_v \le I$. Moreover, $y' - \vartheta_v y' = \frac{2(y' \cdot v)}{|v|^2} v \in \mathbb{Z} e_1 + \mathbb{Z} e_3$ has $\ell^\infty$-norm $\frac{2(y' \cdot v)}{|v|^2} \ge \lceil a/2 \rceil$ (since $2(y' \cdot v) \ge a$ when $|v|^2 = 1$ and $y' \cdot v \ge a/2$ when $|v|^2 = 2$), and the same holds for $q'$. Thus $\|[\tau_{y'} F]\|_v^2 = U(y' - \vartheta_v y') \le u_{\lceil a/2 \rceil}$ and $\|[\tau_{q'} F]\|_v^2 \le u_{\lceil a/2 \rceil}$, giving $|\Delta_v^2 U(x)| \le \frac{1}{4 j^2} u_{\lceil a/2 \rceil}$ (cf. [Dam26, `density.md`, Section 1.1, (D5)–(D6)]).

Now set $v_+ := e_3 + e_1$ and $v_- := e_3 - e_1$. Following [Hua26, Section 14.5.2, p. 77], direct expansion of the shift operators gives the exact identity

$$
\Delta_{2 e_1}^2 U(x)
= \Delta_{v_-}^2 U(x + v_+) + \Delta_{v_-}^2 U(x - v_+) + 2 \Delta_{v_+}^2 U(x)
- \Delta_{e_3}^2 U(x + e_3) - \Delta_{e_3}^2 U(x - e_3) - 2 \Delta_{e_3}^2 U(x).
\tag{4.2}
$$

Evaluate (4.2) at $x = R e_3$ for $R \ge 32$. Because $v_+ \cdot v_- = 0$, the first three terms have $|v|^2 = 2$ and $\ell = R$, so $\ell - |v|^2 = R - 2$, $a = \lfloor (R - 2)/2 \rfloor \ge (R - 3)/2$, $j = \lfloor a/4 \rfloor \ge (a - 3)/4 \ge (R - 9)/8 \ge R/12$ (since $R \ge 27$), and $\lceil a/2 \rceil \ge (R - 3)/4 \ge R/5 \ge \lfloor R/5 \rfloor$ (since $R \ge 15$); each of these three second differences is therefore at most $\frac{36}{R^2} u_{\lfloor R/5 \rfloor}$. The last three terms have $|v|^2 = 1$ and $\ell \in \{R - 1, R, R + 1\}$, so $\ell - |v|^2 \ge R - 2$, $a \ge (R - 3)/2$, $j = \lfloor a/2 \rfloor \ge (a - 1)/2 \ge (R - 5)/4 \ge R/6$ (since $R \ge 15$), and $\lceil a/2 \rceil \ge \lfloor R/5 \rfloor$; each is at most $\frac{9}{R^2} u_{\lfloor R/5 \rfloor}$. Summing with weights $(1 + 1 + 2) \cdot 36 + (1 + 1 + 2) \cdot 9 = 180$ yields (4.1). $\square$

**Theorem 4.2 (Pure-lattice $\mathbb{Z}_2$-odd $O(R^{-4} G)$ and $O(R^{-5})$ decay, and charge-$(0, 1, 0)$ bound).**
1. *For every $\beta \ge 0$ and every integer $R \ge 160$, with $p = (1, 1, 0)$,*

$$
0 \le \langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_\beta
= \frac{1}{4} \Delta_{2 e_1}^2 \Delta_{2 e_2}^2 G_\beta(R e_3)
\le \frac{291600}{R^4} \, G_\beta(\lfloor R/25 \rfloor e_1).
\tag{4.3}
$$

   *If in addition $0 \le \beta \le \beta_c$, then $\langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_\beta \le 558122400\, R^{-5}$ for all $R \ge 160$.*
2. *Let $\beta > 0$, $s \ge 1$, $s' := \max(s, 2)$, and let $C(s, \beta)$ be as in (3.12). For all real observables $V, W$ supported in $Q_s$ of charge $(1, 1, 1)$ ($\mathbb{Z}_2$-odd and odd under $\rho_1, \rho_2$) and all integers $R \ge \max(160, 2s' + 2)$,*

$$
\bigl|\langle V \, \tau_{R e_3} W \rangle_\beta\bigr|
\le 291600 \, C(s, \beta) \|V\|_\infty \|W\|_\infty \, R^{-4} G_\beta(\lfloor R/25 \rfloor e_1),
\tag{4.4}
$$

   *and for $0 < \beta \le \beta_c$ (in particular $\beta = \beta_c$), $|\langle V \, \tau_{R e_3} W \rangle_\beta| \le 558122400\, C(s, \beta) \|V\|_\infty \|W\|_\infty R^{-5}$. If $V, W$ are also odd under $\rho_3$ (in particular, every $\mathbb{Z}_2$-odd $A_{1u}$ lattice pseudoscalar or $A_{2u}$ observable), then for every $x \in \mathbb{Z}^3$ with $\|x\|_\infty \ge \max(160, 2s' + 2)$, both bounds hold for $|\langle V \, \tau_x W \rangle_\beta|$ with $R = \|x\|_\infty$ (and hence $|\langle V \, \tau_x W \rangle_{\beta_c}| \le C''(s) \|V\|_\infty \|W\|_\infty \|x\|_\infty^{-5}$ for all $x \in \mathbb{Z}^3 \setminus \{0\}$, with $C''(s) := \max(558122400\, C(s, \beta_c), \max(160, 2s'+2)^5)$).*
3. *For all $\beta > 0$, $s \ge 1$, $R \ge \max(32, 2s' + 2)$, and all real observables $V, W$ supported in $Q_s$ of charge $(0, 1, 0)$ ($\mathbb{Z}_2$-even, $\rho_1$-odd, $\rho_2$-even), with $F_2 = \sigma_{e_2} \sigma_{-e_2}$,*

$$
\bigl|\langle V \, \tau_{R e_3} W \rangle_\beta\bigr|
\le 45 \, C(s, \beta) \|V\|_\infty \|W\|_\infty \, R^{-2} \mathrm{Cov}_\beta\bigl(F_2, \tau_{\lfloor R/5 \rfloor e_3} F_2\bigr).
\tag{4.5}
$$

*Proof.* (1) Nonnegativity holds by Theorem 3.1(3)(a). Put $F := \sigma_{e_2} - \sigma_{-e_2}$, which is supported in $\{x_1 = x_3 = 0\}$. Then $u_3(p) = -\frac{1}{2}(\tau_{e_1} F - \tau_{-e_1} F)$, so by translation invariance, with $U(x) := \langle F \, \tau_x F \rangle_\beta$,

$$
\langle u_3(p) \, \tau_{R e_3} u_3(p) \rangle_\beta
= \frac{1}{4}\bigl(2 U(R e_3) - U(R e_3 + 2 e_1) - U(R e_3 - 2 e_1)\bigr)
= -\frac{1}{4} \Delta_{2 e_1}^2 U(R e_3).
$$

Likewise $U(x) = -\Delta_{2 e_2}^2 G_\beta(x)$, giving the equality in (4.3). For $R \ge 160$, Lemma 4.1 gives $|\Delta_{2 e_1}^2 U(R e_3)| \le 180 R^{-2} U(m e_3)$ where $m := \lfloor R/5 \rfloor \ge 32$. Applying Lemma 4.1 to $\sigma_0$ (with $e_1$ and $e_2$ exchanged by $O_h$ symmetry) gives $U(m e_3) = |\Delta_{2 e_2}^2 G_\beta(m e_3)| \le 180 m^{-2} G_\beta(\lfloor m/5 \rfloor e_3) = 180 m^{-2} G_\beta(\lfloor R/25 \rfloor e_1)$. Since $m \ge (R - 4)/5 \ge R/6$ (as $R \ge 24$), we get $\frac{1}{4} \cdot 180 \cdot 180 \cdot 36 = 291600$, proving (4.3). When $0 \le \beta \le \beta_c$, put $k := \lfloor R/25 \rfloor \ge 6$; then $R \le 25 k + 24 \le 29 k$, so Lemma 2.3(3) gives $G_\beta(k e_1) \le 66/k \le 66 \cdot 29 / R$, and $291600 \cdot 66 \cdot 29 = 558122400$.

(2) The axial bounds combine Theorem 3.3 ($q = (1, 1, 1)$) with (1). Now suppose $V, W$ are also odd under $\rho_3$ (note that in $O_h$, $A_{1u}$ is the determinant character $\det$, and $A_{2u}$ is $-1$ on $\rho_1, \rho_2, \rho_3$ and $+1$ on $\rho_{ij}$; both satisfy $\rho_1 = \rho_2 = \rho_3 = -1$). Given $x \in \mathbb{Z}^3$ with $R := \|x\|_\infty \ge \max(160, 2s' + 2)$, choose $k \in \{1, 2, 3\}$ with $|x_k| = R$. By permuting coordinate $k$ to $3$ (which preserves $Q_s$, $\|V\|_\infty$, $\|W\|_\infty$, and oddness under all three coordinate reflections) and applying $\rho_3$ if $x_3 < 0$, we may assume $x_3 = R$. Let $\vartheta$ be the reflection across $\{z_3 = R/2\}$ (site mirror for even $R$, bond mirror for odd $R$). Since $s \le s' < R/2$, $V$ is supported in $\{z_3 \le R/2\}$ and $\tau_x W$ in $\{z_3 \ge R/2\}$. Applying Cauchy–Schwarz to Lemma 2.1(3) (with $A = V$ and $B = \vartheta(\tau_x W)$) and noting $\vartheta V = \tau_{R e_3}(\rho_3 V) = -\tau_{R e_3} V$ and $\vartheta(\tau_x W) = \tau_{x - R e_3}(\rho_3 W) = -\tau_{x - R e_3} W$, we obtain

$$
\bigl|\langle V \, \tau_x W \rangle_\beta\bigr|
\le \bigl(-\langle V \, \tau_{R e_3} V \rangle_\beta\bigr)^{1/2} \bigl(-\langle W \, \tau_{R e_3} W \rangle_\beta\bigr)^{1/2}.
\tag{4.6}
$$

Applying (4.4) to both factors yields the all-direction bound. For $1 \le \|x\|_\infty < \max(160, 2s' + 2)$, trivially $|\langle V \, \tau_x W \rangle_{\beta_c}| \le \|V\|_\infty \|W\|_\infty \le C''(s) \|V\|_\infty \|W\|_\infty \|x\|_\infty^{-5}$.

(3) Put $\widetilde F_2 := F_2 - \langle F_2 \rangle_\beta$, supported in $\{x_1 = x_3 = 0\}$, and $U_2(x) := \langle \widetilde F_2 \, \tau_x \widetilde F_2 \rangle_\beta = \mathrm{Cov}_\beta(F_2, \tau_x F_2)$. By (3.11), $u_0(p) u_1(p) = \frac{1}{2}(\tau_{e_1} \widetilde F_2 - \tau_{-e_1} \widetilde F_2)$, so $\langle u_0(p) u_1(p) \, \tau_{R e_3}(u_0(p) u_1(p)) \rangle_\beta = -\frac{1}{4} \Delta_{2 e_1}^2 U_2(R e_3) \le \frac{45}{R^2} \mathrm{Cov}_\beta(F_2, \tau_{\lfloor R/5 \rfloor e_3} F_2)$ by Lemma 4.1. Combining with Theorem 3.3 ($q = (0, 1, 0)$) gives (4.5). $\square$

### 4.2. Opposite-sign reflection-positivity angular rigidity for $T_{2g}$ kernels

To state both the Ising bound and its sharpness (Proposition 7.1(3)) cleanly, call a triple of index labels $\mathcal{I} := \{12, 23, 31\}$ a *$T_{2g}$ index set*, with the standard $O_h$ signed-permutation action defined by the quadratic monomials $q_{12}(x) = x_1 x_2$, $q_{23}(x) = x_2 x_3$, $q_{31}(x) = x_3 x_1$: for each $g \in O_h$ and $\alpha \in \mathcal{I}$, write $q_\alpha(g^{-1} x) = s(g, \alpha) q_{g \cdot \alpha}(x)$ with $s(g, \alpha) \in \{-1, 1\}$ and $g \cdot \alpha \in \mathcal{I}$. (In particular, for $\alpha = 12$: $s(\rho_1, 12) = s(\rho_2, 12) = -1$, $s(\rho_3, 12) = s(\rho_{12}, 12) = +1$, all fixing $12$; and $\vartheta_{e_1 \mp e_3}$ sends $12$ to $\pm 23$.)

A *delayed $T_{2g}$ reflection-positive kernel* on $\mathbb{Z}^3$ is a family of real functions $U_{\alpha, \alpha'} : \mathbb{Z}^3 \to [-1, 1]$ ($\alpha, \alpha' \in \mathcal{I}$) satisfying:
- (T1) $U_{\alpha, \alpha'}(-x) = U_{\alpha', \alpha}(x)$ and $U_{\alpha, \alpha'}(x) = s(g, \alpha) s(g, \alpha') U_{g \cdot \alpha, g \cdot \alpha'}(g x)$ for all $g \in O_h$ and $x \in \mathbb{Z}^3$;
- (T2) for every $v \in \mathcal{N}$, every $c \in \{0, -|v|^2/2\}$ (with $\vartheta_{v, c}(x) := x - \frac{2(x \cdot v - c)}{|v|^2} v$ the reflection across $\{x \cdot v = c\}$), and every finite family of triples $(c_r, \alpha_r, x_r) \in \mathbb{R} \times \mathcal{I} \times \mathbb{Z}^3$ with $x_r \cdot v \ge |v|^2$,

$$
\sum_{r, r'} c_r c_{r'} \, s(\vartheta_v, \alpha_{r'}) \, U_{\alpha_r, \vartheta_v \cdot \alpha_{r'}}\bigl(x_r - \vartheta_{v, c}(x_{r'})\bigr) \ge 0.
\tag{4.7}
$$

For the Ising model at any $\beta \ge 0$, setting $T_{12}^{\mathrm{lat}}$ as in (3.10), $T_{23}^{\mathrm{lat}} := \rho_{13} T_{12}^{\mathrm{lat}} = \frac{1}{2}(\sigma_{(0,1,-1)}\sigma_{(0,-1,1)} - \sigma_{(0,1,1)}\sigma_{(0,-1,-1)})$, and $T_{31}^{\mathrm{lat}} := \rho_{23} T_{12}^{\mathrm{lat}} = \frac{1}{2}(\sigma_{(-1,0,1)}\sigma_{(1,0,-1)} - \sigma_{(1,0,1)}\sigma_{(-1,0,-1)})$, the family $U_{\alpha, \alpha'}(x) := \langle \tau_x T_\alpha^{\mathrm{lat}} \cdot T_{\alpha'}^{\mathrm{lat}} \rangle_\beta$ satisfies (T1)–(T2): indeed $|T_\alpha^{\mathrm{lat}}| \le 1$, $g T_\alpha^{\mathrm{lat}} = s(g, \alpha) T_{g \cdot \alpha}^{\mathrm{lat}}$ for all $g \in O_h$, and every $z \in \mathrm{supp}(T_\alpha^{\mathrm{lat}})$ satisfies $|z \cdot v| \le |v|^2$ (at most $1$ for axial $v$, at most $2$ for diagonal $v$), so $x_r \cdot v \ge |v|^2$ puts $\mathrm{supp}(\tau_{x_r} T_{\alpha_r}^{\mathrm{lat}}) \subset \{z \cdot v \ge 0\} \subset \{z \cdot v \ge c\}$, and (4.7) is $\langle A \cdot \vartheta_{v, c} A \rangle_\beta \ge 0$ for $A = \sum_r c_r \tau_{x_r} T_{\alpha_r}^{\mathrm{lat}}$ by Lemma 2.1(3). (Note that $U_{12, 12}(x) = \langle T_{12}^{\mathrm{lat}} \, \tau_x T_{12}^{\mathrm{lat}} \rangle_\beta$ since $U_{12, 12}(-x) = U_{12, 12}(x)$.)

**Theorem 4.3 (Opposite-sign reflection-positivity angular rigidity).**
*For every $\varepsilon > 0$, there exists a universal constant $C_\varepsilon < \infty$ such that every delayed $T_{2g}$ reflection-positive kernel $(U_{\alpha, \alpha'})$ on $\mathbb{Z}^3$ satisfies*

$$
\bigl|U_{\alpha, \alpha'}(x)\bigr| \le C_\varepsilon \|x\|_\infty^{-5 + \varepsilon}
\qquad (\alpha, \alpha' \in \mathcal{I},\; x \in \mathbb{Z}^3 \setminus \{0\}).
\tag{4.8}
$$

*In particular, $|\langle T_{12}^{\mathrm{lat}} \, \tau_x T_{12}^{\mathrm{lat}} \rangle_\beta| \le C_\varepsilon \|x\|_\infty^{-5 + \varepsilon}$ for all $\beta \ge 0$ and all $x \in \mathbb{Z}^3 \setminus \{0\}$.*

*Proof.* We may assume $\varepsilon \in (0, 2)$ and set $\gamma := 5 - \varepsilon \in (3, 5)$ and $a := \gamma - 3 \in (0, 2)$.

*Step 1: Transfer operators, envelope, and forward-difference bounds.* Fix any delayed $T_{2g}$ reflection-positive kernel $(U_{\alpha, \alpha'})$ and write $U := U_{12, 12}$. Let $D_{4h} \subset O_h$ be the subgroup of order $16$ generated by $\rho_1, \rho_2, \rho_3, \rho_{12}$. Every $g \in D_{4h}$ satisfies $g \cdot 12 = 12$, so by (T1) $U(g x) = U(x)$ for all $g \in D_{4h}$; in particular $U$ is even and invariant under $\pi/2$-rotation about $e_3$.

For each $v \in \mathcal{N}$, let $\mathcal{K}_v$ be the real Hilbert space generated by formal vectors $b_{\alpha, x}$ ($\alpha \in \mathcal{I}$, $x \cdot v \ge |v|^2$) with inner product $(b_{\alpha, x}, b_{\alpha', y})_v := s(\vartheta_v, \alpha') U_{\alpha, \vartheta_v \cdot \alpha'}(x - \vartheta_v y)$, which is symmetric by (T1) (using $s(\vartheta_v, \vartheta_v \cdot \alpha') = s(\vartheta_v, \alpha')$) and positive semidefinite by (T2) with $c = 0$. Since $\vartheta_v(y + v) = \vartheta_v y - v = \vartheta_{v, -|v|^2/2}(y)$, the shift $T_v b_{\alpha, x} := b_{\alpha, x + v}$ is symmetric, satisfies $(A, T_v A)_v \ge 0$ by (T2) with $c = -|v|^2/2$, and satisfies $\|T_v^m A\|_v^2 \le (\sum_r |c_r|)^2$ (as $|U_{\alpha, \alpha'}| \le 1$). By the same log-convexity iteration as in Lemma 2.1(4), $T_v$ extends to a self-adjoint operator on $\mathcal{K}_v$ with $0 \le T_v \le I$.

For integers $m \ge 2$, put $u_\parallel(m) := U(m e_3) = (b_{12, e_3}, T_{e_3}^{m-2} b_{12, e_3})_{e_3}$ and $u_\perp(m) := -U(m e_1) = (b_{12, e_1}, T_{e_1}^{m-2} b_{12, e_1})_{e_1}$, and define $M(m) := \max(u_\parallel(m), u_\perp(m))$. Then $0 \le M(m) \le 1$ and $M$ is nonincreasing on $\mathbb{Z}_{\ge 2}$. For any $\alpha, \alpha' \in \mathcal{I}$ and $x \in \mathbb{Z}^3$ with $m := \|x\|_\infty \ge 2$, choose $i \in \{1, 2, 3\}$ with $|x_i| = m$; by (T1) (replacing $x$ by $-x$ and swapping $\alpha, \alpha'$ if $x_i < 0$) assume $x_i = m$. Put $v := e_i$, $x' := x - (m - 1) e_i$ (so $x' \cdot e_i = 1$), and note that $(b_{\alpha, x'}, T_{e_i}^{m-2} b_{\alpha', e_i})_{e_i} = s(\rho_i, \alpha') U_{\alpha, \alpha'}(x' + (m - 1) e_i) = s(\rho_i, \alpha') U_{\alpha, \alpha'}(x)$. Since $T_{e_i}^{m-2} \ge 0$, Cauchy–Schwarz gives

$$
\bigl|U_{\alpha, \alpha'}(x)\bigr|
\le (b_{\alpha, x'}, T_{e_i}^{m-2} b_{\alpha, x'})_{e_i}^{1/2} (b_{\alpha', e_i}, T_{e_i}^{m-2} b_{\alpha', e_i})_{e_i}^{1/2}
\le M(m),
\tag{4.9}
$$

because by (T1) $(b_{\alpha, y}, T_{e_i}^{m-2} b_{\alpha, y})_{e_i} = s(\rho_i, \alpha) U_{\alpha, \alpha}(m e_i)$ (for $y \cdot e_i = 1$) equals $u_\perp(m)$ if $i$ appears in $\alpha$ and $u_\parallel(m)$ otherwise.

Next, for any $v \in \mathcal{N}$, any $x \in \mathbb{Z}^3$ with $\ell := x \cdot v \ge 40$, and any integers $j \ge 1$, $l \ge 1$, put $a_0 := \lfloor \ell/2 \rfloor$, $b_0 := \lceil \ell/2 \rceil$, choose a signed basis vector $e$ with $e \cdot v = 1$, set $q := b_0 e$, $y := x + \vartheta_v q$ (so $y - \vartheta_v q = x$ and $y \cdot v = a_0$), $r := \lfloor a_0 / (2|v|^2) \rfloor$, $y' := y - r v$, and $q' := q - r v$. Since $\ell \ge 40$, we have $a_0 \ge (\ell - 1)/2$, $r \ge (a_0 - 3)/4 \ge (\ell - 7)/8$, so $2r \ge (\ell - 7)/4 \ge \ell/6$ and $r \ge 5$; also $y' \cdot v = a_0 - r |v|^2 \ge a_0/2 \ge (\ell - 1)/4 \ge \ell/5 \ge 8 \ge |v|^2$, and similarly $q' \cdot v \ge \ell/5 \ge |v|^2$. With $\alpha' := \vartheta_v \cdot 12$ and $s_v := s(\vartheta_v, 12)$, we have $(b_{12, y'}, T_v^{2r + k l} b_{\alpha', q'})_v = s_v U(x + k l v)$, so the $j$-th forward difference $\delta_{l v}^j U(x) = \sum_{k=0}^j (-1)^{j-k} \binom{j}{k} U(x + k l v)$ equals $s_v (b_{12, y'}, T_v^{2r} (T_v^l - I)^j b_{\alpha', q'})_v$. For $t \in [0, 1]$, using $1 - t^l \le l(1 - t)$ and $t^{m_0} (1 - t) \le \frac{1}{m_0 + 1}$ for every integer $m_0 \ge 0$ (applied to $m_0 = \lfloor 2r/j \rfloor$, so $j m_0 \le 2r$ and $m_0 + 1 > 2r/j$), we obtain $t^{2r}(1 - t^l)^j \le (j l / (2r))^j \le (6 j l / \ell)^j$. Moreover, $\|y' - \vartheta_v y'\|_\infty = \frac{2(y' \cdot v)}{|v|^2} \ge y' \cdot v \ge \lfloor \ell/5 \rfloor \ge 2$, and likewise for $q'$, so (4.9) bounds both $\|b_{12, y'}\|_v^2$ and $\|b_{\alpha', q'}\|_v^2$ by $M(\lfloor \ell/5 \rfloor)$. Therefore

$$
\bigl|\delta_{l v}^j U(x)\bigr| \le \left(\frac{6 j l}{x \cdot v}\right)^j M\bigl(\lfloor (x \cdot v)/5 \rfloor\bigr)
\qquad (v \in \mathcal{N},\; x \cdot v \ge 40,\; j, l \ge 1).
\tag{4.10}
$$

In particular, for any $x \in \mathbb{Z}^3$ with $r_0 := \|x\|_\infty \ge 40$, pick $i$ with $|x_i| = r_0$ and $s_i := \mathrm{sgn}(x_i) \in \{-1, 1\}$. For $k = i$, (4.10) with $v = s_i e_i$ gives $|U(x + s_i e_i) - U(x)| \le \frac{6}{r_0} M(\lfloor r_0/5 \rfloor)$. For $k \ne i$, let $s_k \in \{-1, 1\}$ satisfy $s_k x_k \ge 0$; then $v_1 := s_i e_i$ and $v_2 := s_i e_i + s_k e_k$ satisfy $x \cdot v_2 = r_0 + |x_k| \ge r_0$ and $(x + s_k e_k) \cdot v_1 = r_0$, so $|U(x + s_k e_k) - U(x)| \le |U(x + v_2) - U(x)| + |U(x + v_2) - U(x + s_k e_k)| \le \frac{12}{r_0} M(\lfloor r_0/5 \rfloor)$. Thus for every unit edge $\{x, y\}$ of $\mathbb{Z}^3$ with $\min(\|x\|_\infty, \|y\|_\infty) \ge 40$, we have $|U(x) - U(y)| \le \frac{12}{\min(\|x\|_\infty, \|y\|_\infty)} M(\lfloor \min(\|x\|_\infty, \|y\|_\infty)/5 \rfloor)$ (if $x$ and $y$ differ in coordinate $k$, choose the endpoint $x$ with $|x_k| < |y_k|$, so $\|x\|_\infty = \min(\|x\|_\infty, \|y\|_\infty)$ and $y - x = s_k e_k$ satisfies $s_k x_k = |x_k| \ge 0$).

*Step 2: Record-scale compactness.* Suppose for contradiction that (4.8) fails. Since $|U_{\alpha, \alpha'}(x)| \le 1$ at $\|x\|_\infty = 1$ and $|U_{\alpha, \alpha'}(x)| \le M(\|x\|_\infty)$ for $\|x\|_\infty \ge 2$, for each integer $n \ge 1$ there exist a delayed $T_{2g}$ reflection-positive kernel $(U_{\alpha, \alpha'}^{(n)})$ and an integer $R_n' \ge 2$ with $(R_n')^\gamma M^{(n)}(R_n') \ge n$. Choose $R_n \in \{2, \dots, R_n'\}$ maximizing $r^\gamma M^{(n)}(r)$ over $2 \le r \le R_n'$. Then $R_n^\gamma M^{(n)}(R_n) \ge n$, and since $M^{(n)}(R_n) \le 1$ we have $R_n \ge n^{1/\gamma} \to \infty$ and $M^{(n)}(R_n) > 0$. Define $F_n(x) := U_{12, 12}^{(n)}(x) / M^{(n)}(R_n)$. By the record property for $2 \le r \le R_n$ and monotonicity of $M^{(n)}$ for $r \ge R_n$,

$$
\frac{M^{(n)}(r)}{M^{(n)}(R_n)} \le \max\!\left(\left(\frac{R_n}{r}\right)^\gamma, 1\right) \qquad (r \ge 2),
\tag{4.11}
$$

and $\max(F_n(R_n e_3), -F_n(R_n e_1)) = 1$. Extend $x/R_n \mapsto F_n(x)$ to $\mathbb{R}^3$ by piecewise-affine interpolation on a fixed Freudenthal (six-simplex) triangulation of each cube of $R_n^{-1} \mathbb{Z}^3$. On every compact annulus $\{\rho \le \|y\|_\infty \le \rho^{-1}\}$ ($\rho \in (0, 1)$), for $R_n$ sufficiently large, (4.9), (4.11), and the unit-edge bound from Step 1 make these interpolants uniformly bounded (by $2^\gamma \rho^{-\gamma}$) and uniformly Lipschitz (with constant depending only on $\rho$ and $\gamma$). By Arzelà–Ascoli and a diagonal extraction over $\rho = 2^{-k}$, passing to a subsequence (still indexed by $n$), there is a continuous function $f : \mathbb{R}^3 \setminus \{0\} \to \mathbb{R}$ such that:
1. $\sup\{|F_n(x) - f(x/R_n)| : x \in \mathbb{Z}^3,\, x/R_n \in K\} \to 0$ for every compact $K \subset \mathbb{R}^3 \setminus \{0\}$;
2. $f$ is $D_{4h}$-invariant, $\max(f(e_3), -f(e_1)) = 1$, and $|f(y)| \le \max(\|y\|_\infty^{-\gamma}, 1) \le 3^{\gamma/2} \max(|y|^{-\gamma}, 1)$ for all $y \in \mathbb{R}^3 \setminus \{0\}$;
3. for every $v \in \mathcal{N}$, $L \ge 1$, $y \in \mathbb{R}^3$ with $y \cdot v \ge L/4$, $1 \le j \le 4$, and $t > 0$, we have $|\delta_{t v}^j f(y)| \le 20^\gamma (24 j t / L)^j$ (take $x_n \in \mathbb{Z}^3$ with $x_n/R_n \to y$ and $l_n := \max(1, \lfloor t R_n \rfloor)$ in (4.10), use (4.11) with $\lfloor (x_n \cdot v)/5 \rfloor / R_n \to (y \cdot v)/5 \ge L/20 \ge 1/20$, and let $n \to \infty$).

*Step 3: Once-subtracted Fourier density.* Choose a smooth radial function $\chi_0 \in C_c^\infty(\mathbb{R}^3)$ with $0 \le \chi_0 \le 1$, $\chi_0(y) = 1$ for $|y| \le 1$, and $\chi_0(y) = 0$ for $|y| \ge 2$. Set $\eta(y) := \chi_0(y/2) - \chi_0(y)$, which is radial, supported in $\{1 \le |y| \le 4\}$, and satisfies $\chi_0(y) + \sum_{m=0}^\infty \eta(y/2^m) = 1$ for all $y \in \mathbb{R}^3$. Because $\gamma < 5$, we have $|y|^2 |f(y)| \le C_\gamma |y|^{2 - \gamma} \in L^1(\{|y| \le 2\})$. Define

$$
C_{\mathrm{in}}(p) := \int_{\mathbb{R}^3} \chi_0(y) f(y) \bigl(\cos(p \cdot y) - 1\bigr)\, dy \qquad (p \in \mathbb{R}^3).
$$

Using $|\cos(p \cdot y) - 1| \le \min(2, \frac{1}{2}|p|^2 |y|^2)$, $C_{\mathrm{in}}$ is continuous, real, and $D_{4h}$-invariant on $\mathbb{R}^3$. For $|p| \le 1$, $|C_{\mathrm{in}}(p)| \le C_\gamma$; for $|p| > 1$, splitting at $|y| = 1/|p|$ gives

$$
|C_{\mathrm{in}}(p)| \le C_\gamma \int_0^{1/|p|} |p|^2 r^{4 - \gamma}\, dr + C_\gamma \int_{1/|p|}^2 r^{2 - \gamma}\, dr \le C'_\gamma |p|^{\gamma - 3} = C'_\gamma |p|^a,
$$

since $4 - \gamma > -1$ and $2 - \gamma < -1$. For the outer shells $L = 2^m$ ($m \ge 0$), follow [Qiu26, Proposition 3.3]: for each of the $24$ tuples $q = (i, s_1, s_2, s_3)$ with $i \in \{1, 2, 3\}$ and $s_1, s_2, s_3 \in \{-1, 1\}$, let $\{j_1, j_2\} = \{1, 2, 3\} \setminus \{i\}$ and set $b_{q, 1} := s_i e_i$, $b_{q, 2} := s_i e_i + s_{j_1} e_{j_1}$, $b_{q, 3} := s_i e_i + s_{j_2} e_{j_2} \in \mathcal{N}$. The open sets $\Omega_q := \{u \in S^2 : u \cdot b_{q, r} > \frac{1}{2} \text{ for } r = 1, 2, 3\}$ cover $S^2$ (since $\max_i |u_i| \ge 1/\sqrt{3} > 1/2$). Pick a smooth partition of unity $\{\theta_q\}$ on $S^2$ subordinate to $\{\Omega_q\}$, and put $\zeta_{L, q}(y) := \eta(y/L) \theta_q(y/|y|)$ and $f_{L, q} := \zeta_{L, q} f$. For any $p \in \mathbb{R}^3 \setminus \{0\}$, we have $|p_i| = |p \cdot b_{q, 1}|$ and $|p_{j_r}| = |p \cdot (b_{q, r+1} - b_{q, 1})|$, so $\max_{r \in \{1, 2, 3\}} |p \cdot b_{q, r}| \ge \|p\|_\infty / 2 \ge |p| / (2\sqrt{3})$. Fix $b = b_{q, r}$ attaining this maximum. If $0 < t \le L/64$ and $\delta_{t b}^4 f_{L, q}(y) \ne 0$, then some $y' = y + k t b$ ($0 \le k \le 4$) lies in $\mathrm{supp}\,\zeta_{L, q}$, so $|y'| \in [L, 4L]$, $y' \cdot b > L/2$, hence $|y| \le 4L + 4\sqrt{2}(L/64) < 5L$ and $y \cdot b \ge L/2 - 4 t |b|^2 \ge 3L/8 > L/4$. By the discrete Leibniz rule $\delta_h^4(g f)(y) = \sum_{j=0}^4 \binom{4}{j} (\delta_h^{4-j} g)(y + j h) (\delta_h^j f)(y)$, smoothness of $\zeta_{1, q}$ (giving $|\delta_{t b}^{4-j} \zeta_{L, q}| \le C (t/L)^{4-j}$), and Step 2(2)–(3), we obtain $|\delta_{t b}^4 f_{L, q}(y)| \le C_\gamma (t/L)^4$ and thus $\|\delta_{t b}^4 f_{L, q}\|_1 \le C_\gamma L^{-1} t^4$. Writing $\widehat f_{L, q}(p) := \int f_{L, q}(y) e^{-i p \cdot y}\, dy$, we have $\widehat{\delta_{t b}^4 f_{L, q}}(p) = (e^{i t p \cdot b} - 1)^4 \widehat f_{L, q}(p)$. When $|p \cdot b| \ge 64\pi / L$, taking $t = \pi / |p \cdot b| \le L/64$ gives $|\widehat f_{L, q}(p)| \le \frac{1}{16} \|\delta_{t b}^4 f_{L, q}\|_1 \le C_\gamma L^{-1} |p|^{-4}$; otherwise $|\widehat f_{L, q}(p)| \le \|f_{L, q}\|_1 \le C_\gamma L^3$. Put $f_L(y) := \eta(y/L) f(y) = \sum_q f_{L, q}(y)$, which is even, so $\widehat f_L(p) := \int f_L(y) e^{-i p \cdot y}\, dy = \int \eta(y/L) f(y) \cos(p \cdot y)\, dy$. Summing over $q$ and $L = 2^m$ ($m \ge 0$), $C_{\mathrm{out}}(p) := \sum_{m=0}^\infty \widehat f_{2^m}(p)$ converges uniformly on $\{|p| \ge \delta\}$ for every $\delta > 0$, is real and $D_{4h}$-invariant, and satisfies $\sum_{m=0}^\infty |\widehat f_{2^m}(p)| \le C_\gamma |p|^{-3}$ for all $p \in \mathbb{R}^3 \setminus \{0\}$ (in particular $|C_{\mathrm{out}}(p)| \le C_\gamma |p|^{-3}$ for $0 < |p| \le 1$ and $|C_{\mathrm{out}}(p)| \le C_\gamma$ for $|p| \ge 1$).

Set $C(p) := C_{\mathrm{in}}(p) + C_{\mathrm{out}}(p)$ on $\mathbb{R}^3 \setminus \{0\}$. Then $C$ is continuous, real, $D_{4h}$-invariant, and satisfies

$$
|C(p)| \le C_\gamma \bigl(|p|^{-3} + |p|^a\bigr) \qquad (p \in \mathbb{R}^3 \setminus \{0\}).
\tag{4.12}
$$

Moreover, for every even Schwartz function $\phi \in \mathcal{S}(\mathbb{R}^3)$ with $\phi(0) = 0$ and $\widehat\phi(0) = \int \phi(p)\, dp = 0$ (where $\widehat\phi(y) := \int e^{-i y \cdot p} \phi(p)\, dp = \int (\cos(p \cdot y) - 1) \phi(p)\, dp$), we have

$$
\int_{\mathbb{R}^3} f(y) \widehat\phi(y)\, dy = \int_{\mathbb{R}^3} C(p) \phi(p)\, dp.
\tag{4.13}
$$

Indeed, on the inner piece $\iint |\chi_0(y) f(y)| |\cos(p \cdot y) - 1| |\phi(p)|\, dp\, dy \le \frac{1}{2} \bigl(\int_{|y| \le 2} |y|^2 |f(y)|\, dy\bigr) \bigl(\int |p|^2 |\phi(p)|\, dp\bigr) < \infty$, justifying Fubini; on each outer shell $\int \eta(y/L) f(y) \widehat\phi(y)\, dy = \int \widehat f_L(p) \phi(p)\, dp$ by Fubini, and summing over $L = 2^m$ is justified by boundedness of $f$ on $\{|y| \ge 1\}$ with $\widehat\phi \in L^1$ on the left, and by $|\phi(p)| \le C_\phi |p|$ near $0$ (so $\sum_m |\widehat f_{2^m}(p)| |\phi(p)| \le C |p|^{-2}$ near $0$ and decays rapidly at $\infty$) on the right.

*Step 4: Once-subtracted Stieltjes representation on axial and diagonal lines.* Fix $v \in \{e_1, e_1 - e_2\}$, put $\nu := v / |v|$, and let $\epsilon_v := s(\vartheta_v, 12)$, so $\epsilon_{e_1} = -1$ and $\epsilon_{e_1 - e_2} = +1$. Set $\Gamma_v := \mathbb{Z}^3 \cap v^\perp$ (cell area $a_v = |v|$: $1$ for $e_1$, $\sqrt{2}$ for $e_1 - e_2$). For $\varphi \in C_c^\infty(\nu^\perp; \mathbb{C})$, put $A_\varphi(u) := \int_{\nu^\perp} \overline{\varphi(w)} \varphi(w + u)\, dw$ and $K_\varphi(t) := \epsilon_v \int_{\nu^\perp} f(t \nu + u) A_\varphi(u)\, du$ for $t > 0$. Setting $c_n(u) := a_v R_n^{-2} \varphi(u/R_n)$ for $u \in \Gamma_v$ and $m \ge 1$, the vectors $b_{12, v + w}$ satisfy $(v + w) \cdot v = |v|^2$, and $-\vartheta_v \in D_{4h}$ fixes $v$ and negates $\nu^\perp$, so $U_{12, 12}^{(n)}(2 m v + w - u)$ is real and symmetric in $(u, w)$. Splitting $c_n$ into real and imaginary parts,

$$
K_n(m) := \epsilon_v \sum_{u, w \in \Gamma_v} \overline{c_n(u)} c_n(w) F_n(2 m v + w - u)
= \int_{[0, 1]} \lambda^{m - 1}\, d\mu_n(\lambda) \qquad (m \ge 1)
$$

for a finite positive Borel measure $\mu_n$ on $[0, 1]$ (by the spectral theorem for $0 \le T_v^2 \le I$ and $\vartheta_v(v + u) = -v + u$). Put $\Delta t_n := 2|v|/R_n$ and let $\rho_n$ be the pushforward of $\mu_n|_{(0, 1]}$ under $\lambda \mapsto -(\log \lambda)/\Delta t_n$, so $K_n(m) = \int_{[0, \infty)} e^{-(m-1)\Delta t_n E}\, d\rho_n(E)$ for $m \ge 2$. By Step 2(1) and Riemann sums on $R_n^{-1} \Gamma_v$, $K_n(m_n) \to K_\varphi(t)$ whenever $m_n \Delta t_n \to t > 0$. Exactly as in [Qiu26, Proposition 3.2], for each $\alpha_k = 2^{-k}$ ($k \ge 1$), choosing $m_n$ with $(m_n - 1)\Delta t_n \to \alpha_k/2$ shows that the measures $e^{-\alpha_k E} d\rho_n(E)$ are uniformly bounded in total mass and tight on $[0, \infty)$; extracting compatible weak limits along a diagonal subsequence (and noting that for any $t > \alpha_k$, $e^{-((m_n - 1)\Delta t_n - \alpha_k) E} \to e^{-(t - \alpha_k) E}$ uniformly on $[0, \infty)$ as $(m_n - 1)\Delta t_n \to t$) yields a positive Borel measure $\rho_\varphi$ on $[0, \infty)$ such that

$$
K_\varphi(t) = \int_{[0, \infty)} e^{-t E}\, d\rho_\varphi(E) \qquad (t > 0).
\tag{4.14}
$$

Moreover, if $\mathrm{supp}\, A_\varphi \subset \{|u| \le R_\varphi\}$, then $\int_0^1 t^2 K_\varphi(t)\, dt \le \|A_\varphi\|_\infty \int_{|y| \le R_\varphi + 1} |y|^2 |f(y)|\, dy < \infty$ (since $\gamma < 5$). Because $\int_0^1 t^2 e^{-t E}\, dt \ge \frac{1}{3e} (1 + E)^{-3}$ for all $E \ge 0$ (for $E \le 1$ it is $\ge \frac{1}{3e}$; for $E > 1$ it equals $E^{-3} \int_0^E s^2 e^{-s}\, ds \ge \frac{1}{3e} E^{-3}$), Tonelli's theorem gives $\int_{[0, \infty)} (1 + E)^{-3}\, d\rho_\varphi(E) < \infty$.

Now let $\psi \in C_c^\infty(\mathbb{R} \setminus \{0\})$ be real and even with $\int_{\mathbb{R}} \psi(\omega)\, d\omega = 0$, and put $\widehat\varphi(k) := \int_{\nu^\perp} e^{-i k \cdot w} \varphi(w)\, dw$. Define the even Schwartz function $\phi(\omega \nu + k) := \frac{1}{2(2\pi)^2} \psi(\omega) (|\widehat\varphi(k)|^2 + |\widehat\varphi(-k)|^2)$. Then $\phi(0) = 0$ and $\widehat\phi(t \nu + u) = \widehat\psi(t) \, \mathrm{Re}\, A_\varphi(u)$ (since $A_\varphi(u) = (2\pi)^{-2} \int e^{i k \cdot u} |\widehat\varphi(k)|^2\, dk$ and $A_\varphi(-u) = \overline{A_\varphi(u)}$), where $\widehat\psi(t) = \int \psi(\omega) (\cos(\omega t) - 1)\, d\omega$ satisfies $\widehat\psi(0) = 0$ and $|\widehat\psi(t)| \le C_\psi \min(t^2, (1 + |t|)^{-2})$. Since $\vartheta_v \in D_{4h}$ fixes $\nu^\perp$ and reverses $\nu$, and $K_\varphi(t)$ is real, (4.13) and $C(\omega \nu - k) = C(\omega \nu + k)$ (as $-\vartheta_v \in D_{4h}$) yield

$$
\epsilon_v \int_{\mathbb{R}} \psi(\omega) S_\varphi(\omega^2)\, d\omega
= \int_{\mathbb{R}} \widehat\psi(t) K_\varphi(|t|)\, dt,
\qquad
S_\varphi(\omega^2) := \int_{\nu^\perp} |\widehat\varphi(k)|^2 C(\omega \nu + k)\, \frac{dk}{(2\pi)^2}.
$$

(Here Fubini on the spatial side holds because $|f(t\nu + u) \widehat\psi(t) A_\varphi(u)| \le C_\psi t^2 |f(t\nu + u)| |A_\varphi(u)|$ for $|t| \le 1$ and $f$ is bounded for $|t| \ge 1$.) Insert (4.14). Since $\int_{\mathbb{R}} |\widehat\psi(t)| e^{-E |t|}\, dt$ is at most $\|\widehat\psi\|_1$ for $E \le 1$ and at most $C_\psi \int_{\mathbb{R}} t^2 e^{-E |t|}\, dt = 4 C_\psi E^{-3}$ for $E > 1$, Fubini applies. The atom at $E = 0$ contributes $\int_{\mathbb{R}} \widehat\psi(t)\, dt = 2\pi \psi(0) = 0$. For $E > 0$, using $\int_{\mathbb{R}} \psi(\omega)\, d\omega = 0$,

$$
\int_{\mathbb{R}} \widehat\psi(t) e^{-E |t|}\, dt
= \int_{\mathbb{R}} \psi(\omega) \frac{2E}{\omega^2 + E^2}\, d\omega
= \int_{\mathbb{R}} \psi(\omega) \frac{2E(1 - \omega^2)}{(\omega^2 + E^2)(1 + E^2)}\, d\omega.
$$

Because $\mathrm{supp}\,\psi$ is a compact subset of $\mathbb{R} \setminus \{0\}$, the kernel is bounded by $C'_\psi (1 + E)^{-3}$ on $\mathrm{supp}\,\psi$, so Fubini applies again. Both $\omega \mapsto \epsilon_v S_\varphi(\omega^2)$ and $\omega \mapsto \int_{(0, \infty)} \frac{2E(1 - \omega^2)}{(\omega^2 + E^2)(1 + E^2)}\, d\rho_\varphi(E)$ are continuous and even on $\mathbb{R} \setminus \{0\}$ (by (4.12), rapid decay of $\widehat\varphi$, and dominated convergence), and their difference integrates to $0$ against every even $\psi \in C_c^\infty(\mathbb{R} \setminus \{0\})$ of mean zero; hence their difference is constant on $\mathbb{R} \setminus \{0\}$. Evaluating at $\omega = 1$ gives, for all $Z = \omega^2 > 0$,

$$
\epsilon_v \bigl(S_\varphi(Z) - S_\varphi(1)\bigr)
= (1 - Z) \int_{(0, \infty)} \frac{2E}{(Z + E^2)(1 + E^2)}\, d\rho_\varphi(E).
$$

Now fix $k_0 \in \nu^\perp$, pick $\varphi_0 \in C_c^\infty(\nu^\perp)$ with $\|\varphi_0\|_2 = 1$, and set $\varphi_\ell(u) := \ell^{-1} e^{i k_0 \cdot u} \varphi_0(u/\ell)$ ($\ell \ge 1$). Then $S_{\varphi_\ell}(Z) = \int_{\nu^\perp} |\widehat\varphi_0(q)|^2 C(\sqrt{Z}\,\nu + k_0 + q/\ell)\, \frac{dq}{(2\pi)^2} \to C(\sqrt{Z}\,\nu + k_0)$ as $\ell \to \infty$ for every $Z > 0$, by (4.12) and dominated convergence (since $|\sqrt{Z}\,\nu + k_0 + q/\ell| \ge \sqrt{Z}$ and $|\widehat\varphi_0(q)|^2 (1 + |q|^a) \in L^1$). Put $S(Z) := \epsilon_v C(\sqrt{Z}\,\nu + k_0)$, and let $\zeta_\ell$ be the pushforward of $\frac{2E}{(1 + E^2)^2} \mathbf{1}_{E > 0}\, d\rho_{\varphi_\ell}(E)$ under $E \mapsto s = E^2$, viewed as a positive Borel measure on the compact space $[0, \infty]$. With $\kappa_Z(s) := \frac{1 + s}{Z + s}$ and $\kappa_Z(\infty) := 1$ (continuous on $[0, \infty]$ for each $Z > 0$), we have $\epsilon_v(S_{\varphi_\ell}(Z) - S_{\varphi_\ell}(1)) = (1 - Z) \int_{[0, \infty]} \kappa_Z\, d\zeta_\ell$. Setting $Z = 2$ and noting $\kappa_2(s) \ge \frac{1}{2}$ gives $\zeta_\ell([0, \infty]) \le 2 \epsilon_v (S_{\varphi_\ell}(1) - S_{\varphi_\ell}(2))$, which is uniformly bounded as $\ell \to \infty$. Extracting a weak-* limit $\zeta$ on $[0, \infty]$ gives

$$
S(Z) - S(1) = (1 - Z) \int_{[0, \infty]} \frac{1 + s}{Z + s}\, d\zeta(s) \qquad (Z > 0).
\tag{4.15}
$$

For any $A > 0$, set $\widetilde S(Z) := S(A Z)$. Using the identity $(1 - A Z)(A + s) - (1 - A)(A Z + s) = A(1 - Z)(1 + s)$ (and the limit $A(1 - Z)$ at $s = \infty$), (4.15) yields $\widetilde S(Z) - \widetilde S(1) = (1 - Z) \int_{[0, \infty]} \frac{1 + t}{Z + t}\, d\widetilde\zeta(t)$ for a finite positive Borel measure $\widetilde\zeta$ on $[0, \infty]$ (the pushforward of $\frac{A(1+s)^2}{(A+s)^2}\, d\zeta(s)$ under $s \mapsto t = s/A$, with $\widetilde\zeta(\{\infty\}) = A \zeta(\{\infty\})$). Evaluating at $Z = 2$ gives $\widetilde\zeta([0, \infty]) \le 2(\widetilde S(1) - \widetilde S(2)) \le 2(|\widetilde S(1)| + |\widetilde S(2)|)$. Thus $\widetilde S$ extends holomorphically to $\mathbb{C} \setminus (-\infty, 0]$, and on every compact subset $K \subset \mathbb{C} \setminus (-\infty, 0]$ satisfies $|\widetilde S(Z)| \le C_K (|\widetilde S(1)| + |\widetilde S(2)|)$. Moreover, if $|Z + 1| \le \frac{1}{2}$ and $\mathrm{Im}\, Z \ne 0$, then $|1 - Z| \le \frac{5}{2}$, $\frac{1 + t}{|Z + t|} \le \frac{4}{|\mathrm{Im}\, Z|}$ for $0 \le t \le 3$, and $\frac{1 + t}{|Z + t|} \le \frac{1 + t}{t - 3/2} \le 3$ for $t > 3$ (and $\kappa_Z(\infty) = 1 \le 3$), so

$$
|\widetilde S(Z)| \le \bigl(|\widetilde S(1)| + |\widetilde S(2)|\bigr) \left(16 + \frac{20}{|\mathrm{Im}\, Z|}\right)
\qquad \bigl(|Z + 1| \le \tfrac{1}{2},\; \mathrm{Im}\, Z \ne 0\bigr).
\tag{4.16}
$$

*Step 5: Complex-angle continuation and vanishing of $f$.* Adapting [Qiu26, Theorem 4.3], fix $z_0 \ne 0$, $a_0 \in \mathbb{R}$, and $\sigma > 0$, let $\gamma_\sigma(z) := (2\pi \sigma^2)^{-1/2} \exp(-z^2 / (2\sigma^2))$, and put

$$
\Psi(\theta) := \int_{\mathbb{R}} \gamma_\sigma(u - a_0) \, C(e^u \cos\theta, e^u \sin\theta, z_0)\, du \qquad (\theta \in \mathbb{R}).
$$

By (4.12), $|C(p_1, p_2, z_0)| \le C_{z_0, \gamma} (1 + (p_1^2 + p_2^2)^{a/2})$, so the integral converges absolutely, and $\Psi$ has period $\pi/2$ by $D_{4h}$-invariance of $C$. For $\alpha \in \{0, -\pi/4\}$, let $\nu = e_1$ (resp. $(e_1 - e_2)/\sqrt{2}$), let $e_\perp$ be the unit vector in the $(e_1, e_2)$-plane with $(\nu, e_\perp)$ positively oriented, and set $v = e_1$ (resp. $e_1 - e_2$). On each interval $I_k = (k\pi/2, (k+1)\pi/2)$ of $\xi = \theta - \alpha$, let $\varsigma := \mathrm{sgn}(\sin \xi) \in \{-1, 1\}$, $s(\xi) := \varsigma \sin \xi > 0$, and substitute $w = u + \log s(\xi)$ (using $\vartheta_v$-invariance of $C$ to replace $\cos \xi$ by $|\cos \xi|$):

$$
\Psi(\theta) = \epsilon_v \int_{\mathbb{R}} \gamma_\sigma\bigl(w - a_0 - \log s(\xi)\bigr) \, S_{w, \varsigma}(\cot^2 \xi)\, dw,
\qquad
S_{w, \varsigma}(Z) := \epsilon_v C\bigl(e^w \sqrt{Z}\,\nu + \varsigma e^w e_\perp + z_0 e_3\bigr).
$$

By Step 4 (with $k_0 = \varsigma e^w e_\perp + z_0 e_3$ and $A = e^{2w}$), each $S_{w, \varsigma}$ extends holomorphically to $\mathbb{C} \setminus (-\infty, 0]$ with $|S_{w, \varsigma}(1)| + |S_{w, \varsigma}(2)| \le C'_{z_0, \gamma} (1 + e^{a w})$. Since $w \mapsto S_{w, \varsigma}(Z)$ is continuous on $\mathbb{R}$ for each $Z \in (0, \infty)$ and locally uniformly bounded on $\mathbb{C} \setminus (-\infty, 0]$ for $w$ in compact sets, Vitali's theorem implies that $(w, Z) \mapsto S_{w, \varsigma}(Z)$ is continuous on $\mathbb{R} \times (\mathbb{C} \setminus (-\infty, 0])$. On the vertical strip $\Sigma_k := \{\xi = x + i y : x \in I_k,\, y \in \mathbb{R}\}$, we have $\mathrm{Re}\, s(\xi) = \varsigma \sin x \cosh y > 0$, so the principal branch $\log s(\xi)$ is holomorphic with $|\mathrm{Im} \log s(\xi)| < \pi/2$, and $\cot(x + i y) = \frac{\sin 2x - i \sinh 2y}{\cosh 2y - \cos 2x}$ has nonzero real part, so $\cot^2 \xi \notin (-\infty, 0]$. Writing $\mu := a_0 + \mathrm{Re} \log s(\xi)$, we have

$$
\int_{\mathbb{R}} \bigl|\gamma_\sigma(w - a_0 - \log s(\xi))\bigr| (1 + e^{a w})\, dw
\le e^{\pi^2 / (8\sigma^2)} \bigl(1 + e^{a \mu + a^2 \sigma^2 / 2}\bigr).
\tag{4.17}
$$

By Morera's theorem and Fubini's theorem, the integral defines a holomorphic extension of $\Psi$ to $\Sigma_k + \alpha$. Since the excluded lines $\frac{\pi}{2}\mathbb{Z}$ and $-\frac{\pi}{4} + \frac{\pi}{2}\mathbb{Z}$ are disjoint and overlapping strips meet along open real intervals of length $\pi/4$, the identity theorem glues these extensions into a single $\pi/2$-periodic entire function $\Psi$ on $\mathbb{C}$.

For any $\theta = \theta_0 + i y$ with $|y| \ge 2$, choose $\alpha \in \{0, -\pi/4\}$ so that $x := \theta_0 - \alpha$ satisfies $|\sin 2x| \ge 1/\sqrt{2}$ (possible since $\max(|\sin 2\theta_0|, |\cos 2\theta_0|) \ge 1/\sqrt{2}$). Then $|\cot^2(x + i y) + 1| = (\sin^2 x + \sinh^2 y)^{-1} \le (\sinh 2)^{-2} < \frac{1}{2}$ (as $\sinh 2 > 3$), and

$$
|\mathrm{Im} \cot^2(x + i y)| = \frac{2 |\sin 2x| \sinh(2|y|)}{(\cosh 2y - \cos 2x)^2} \ge \frac{\sqrt{2} \sinh(2|y|)}{(\cosh 2y + 1)^2} \ge c_0 e^{-2|y|}
$$

for an absolute constant $c_0 > 0$. Also $|s(x + i y)| = (\sin^2 x + \sinh^2 y)^{1/2} \le \cosh y \le e^{|y|}$, so $e^{a \mathrm{Re} \log s(\xi)} = |s(\xi)|^a \le e^{a |y|}$ (since $a > 0$). Combining (4.16) and (4.17) (and compactness on $[0, \pi/2] \times [-2, 2]$ for $|y| < 2$) yields

$$
|\Psi(\theta)| \le C_{z_0, a_0, \sigma, \gamma} \, e^{(a + 2) |\mathrm{Im}\, \theta|} = C_{z_0, a_0, \sigma, \gamma} \, e^{(\gamma - 1) |\mathrm{Im}\, \theta|} \qquad (\theta \in \mathbb{C}).
\tag{4.18}
$$

For each nonzero $m \in 4\mathbb{Z}$, shifting the contour of $a_m := \frac{2}{\pi} \int_0^{\pi/2} \Psi(\theta) e^{-i m \theta}\, d\theta$ to $\mathrm{Im}\,\theta = -\mathrm{sgn}(m) Y$ ($Y > 0$; vertical sides cancel by $\pi/2$-periodicity) gives $|a_m| \le C_{z_0, a_0, \sigma, \gamma} e^{(\gamma - 1 - |m|) Y}$. Because $\gamma < 5$, we have $\gamma - 1 < 4 \le |m|$, so letting $Y \to \infty$ gives $a_m = 0$. Hence $\Psi$ is constant. Writing $\Psi(\theta) = \int \gamma_1(t) C(e^{a_0 + \sigma t} \cos\theta, e^{a_0 + \sigma t} \sin\theta, z_0)\, dt$ and letting $\sigma \downarrow 0$ (dominated for $\sigma \in (0, 1]$ by $C_{z_0, \gamma} \gamma_1(t)(1 + e^{a(a_0 + |t|)}) \in L^1(\mathbb{R})$) shows that $C(O p) = C(p)$ for every rotation $O \in SO(3)$ fixing $e_3$ and every $p$ with $p_3 \ne 0$, hence for all $p \in \mathbb{R}^3 \setminus \{0\}$ by continuity.

For any even $\psi \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$ and any rotation $O$ fixing $e_3$, let $\phi \in \mathcal{S}(\mathbb{R}^3)$ be the even function with $\widehat\phi = \psi$. Then $\phi_O := \phi \circ O - \phi$ is even, satisfies $\phi_O(0) = 0$ and $\widehat{\phi_O}(0) = \psi(0) - \psi(0) = 0$, so (4.13) gives $\int f(y)(\psi(O y) - \psi(y))\, dy = \int C(p)(\phi(O p) - \phi(p))\, dp = 0$. (To justify the change of variables $p \mapsto O p$ near $0$, subtract $\phi(0)\chi_0(p)$, so that both $\phi - \phi(0)\chi_0$ and its $O$-compose are integrable against $|C(p)|$.) Since $f$ is even and continuous on $\mathbb{R}^3 \setminus \{0\}$, we obtain $f(O y) = f(y)$ for all $y \in \mathbb{R}^3 \setminus \{0\}$; in particular, $f(r, 0, z) = f(r/\sqrt{2}, -r/\sqrt{2}, z)$ for all $r > 0$ and $z \in \mathbb{R}$.

Finally, fix $r > 0$ and any real $g \in C_c^\infty(\mathbb{R})$. Let $\eta_\delta \in C_c^\infty(\mathbb{R})$ be a nonnegative approximate identity of integral $1$, and set $\varphi_\delta(u_\perp, u_3) := \eta_\delta(u_\perp) g(u_3)$ on $\nu^\perp$ (where $u_\perp$ is the coordinate along $e_\perp$). By (4.14), $K_{\varphi_\delta}(r) \ge 0$ for both $v = e_1$ ($\epsilon_{e_1} = -1$) and $v = e_1 - e_2$ ($\epsilon_{e_1 - e_2} = +1$). Letting $\delta \downarrow 0$ yields

$$
-\iint_{\mathbb{R}^2} g(u) g(w) f(r, 0, w - u)\, du\, dw \ge 0
\quad\text{and}\quad
+\iint_{\mathbb{R}^2} g(u) g(w) f(r/\sqrt{2}, -r/\sqrt{2}, w - u)\, du\, dw \ge 0.
$$

Since $f(r, 0, z) = f(r/\sqrt{2}, -r/\sqrt{2}, z)$, the integral $\iint g(u) g(w) f(r, 0, w - u)\, du\, dw$ vanishes for every real $g \in C_c^\infty(\mathbb{R})$. Taking $g = \eta_\delta$ and letting $\delta \downarrow 0$ gives $f(r, 0, 0) = 0$; taking $g(u) = \eta_\delta(u) + \eta_\delta(u - z)$ and letting $\delta \downarrow 0$ gives $2 f(r, 0, 0) + 2 f(r, 0, z) = 0$ (using $f(r, 0, -z) = f(r, 0, z)$ by $\rho_3 \in D_{4h}$), so $f(r, 0, z) = 0$ for all $r > 0$ and $z \in \mathbb{R}$. In particular $f(e_1) = f(1, 0, 0) = 0$, and by continuity of $f$ at $e_3$, $f(e_3) = \lim_{r \downarrow 0} f(r, 0, 1) = 0$. This contradicts $\max(f(e_3), -f(e_1)) = 1$ and proves (4.8). $\square$

**Corollary 4.4 (Pure-lattice $\mathbb{Z}_2$-even $O_\varepsilon(R^{-5+\varepsilon})$ decay and fixed-support pseudoscalar bound).**
1. *For every $\beta > 0$, integer $s \ge 1$, and $\varepsilon > 0$, there exists $C(s, \beta, \varepsilon) < \infty$ such that for all real observables $V, W$ supported in $Q_s$ of charge $(0, 1, 1)$ ($\mathbb{Z}_2$-even and odd under $\rho_1, \rho_2$) and all integers $R \ge 1$,*

$$
\bigl|\langle V \, \tau_{R e_3} W \rangle_\beta\bigr| \le C(s, \beta, \varepsilon) \|V\|_\infty \|W\|_\infty \, R^{-5 + \varepsilon}.
\tag{4.19}
$$

   *If $V, W$ are also odd under $\rho_3$ (in particular, every $\mathbb{Z}_2$-even $A_{1u}$ lattice pseudoscalar or $A_{2u}$ observable), then $|\langle V \, \tau_x W \rangle_\beta| \le C(s, \beta, \varepsilon) \|V\|_\infty \|W\|_\infty \|x\|_\infty^{-5 + \varepsilon}$ for all $x \in \mathbb{Z}^3 \setminus \{0\}$.*
2. *Let $V$ be any fixed real local observable on $\mathbb{Z}^3$ of definite $\mathbb{Z}_2$ parity that is odd under $\rho_1, \rho_2, \rho_3$ (for example, any $A_{1u}$ lattice pseudoscalar). If $\limsup_{R \to \infty} R^{2\Delta} |\langle V \, \tau_{R e_3} V \rangle_{\beta_c}| > 0$ for some $\Delta \in \mathbb{R}$, then $\Delta \ge 5/2$. Moreover, if $V$ is $\mathbb{Z}_2$-odd and $G_{\beta_c}(R e_1) = O(R^{-2\Delta_\sigma})$, then $\Delta \ge \Delta_\sigma + 2$; if $V$ is $\mathbb{Z}_2$-even and $\langle T_{12}^{\mathrm{lat}} \, \tau_{R e_3} T_{12}^{\mathrm{lat}} \rangle_{\beta_c} = O(R^{-6})$, then $\Delta \ge 3$.*

*Proof.* (1) Set $s' := \max(s, 2)$ and $C(s, \beta, \varepsilon) := \max(C(s, \beta) C_\varepsilon, (2s' + 2)^5)$ (for $\varepsilon \in (0, 5]$; for $\varepsilon > 5$ the bound is trivial with $C = 1$). For $R \ge 2s' + 2$, combine Theorem 3.3 ($q = (0, 1, 1)$) with Theorem 4.3; for $1 \le R < 2s' + 2$, use $|\langle V \, \tau_{R e_3} W \rangle_\beta| \le \|V\|_\infty \|W\|_\infty$. When $V, W$ are also odd under $\rho_3$, the all-direction bound follows from (4.6) exactly as in Theorem 4.2(2).

(2) Choose $s \ge 1$ with $\mathrm{supp}\, V \subset Q_s$. If $\Delta < 5/2$, set $\varepsilon := \frac{5}{2} - \Delta > 0$; then $2\Delta - 5 + \varepsilon = -\varepsilon < 0$, so Theorem 4.2(2) (if $V$ is $\mathbb{Z}_2$-odd) or (4.19) (if $V$ is $\mathbb{Z}_2$-even) gives $R^{2\Delta} |\langle V \, \tau_{R e_3} V \rangle_{\beta_c}| \to 0$, a contradiction. The two conditional implications follow directly from (4.4) and Theorem 3.3 ($q = (0, 1, 1)$). $\square$


---

## 5. Conditional CFT Spectral Exclusion under Hypothesis (C)

### 5.1. Hypothesis (C) and the spin-generated radial Hilbert space

For an open set $U \subset \mathbb{R}^3$ and an integer $n \ge 1$, write $\mathrm{Conf}_n(U) := \{(x_1, \dots, x_n) \in U^n : x_i \ne x_j \text{ for all } i \ne j\}$. Put $B_r := \{x \in \mathbb{R}^3 : |x| < r\}$, $B_r^\times := B_r \setminus \{0\}$, $H_+ := \{x \in \mathbb{R}^3 : x_1 > 0\}$, $Q_+ := \{x \in \mathbb{R}^3 : x_1 > 0,\, x_2 > 0\}$, and $\iota(x) := x / |x|^2$ for $x \in \mathbb{R}^3 \setminus \{0\}$. Let $\mathrm{M\ddot{o}b}(\mathbb{R}^3 \cup \{\infty\})$ denote the full Möbius group generated by Euclidean translations, $O(3)$, positive dilations $x \mapsto \lambda x$ ($\lambda > 0$), and $\iota$. For $g \in \mathrm{M\ddot{o}b}(\mathbb{R}^3 \cup \{\infty\})$ and $x \in \mathbb{R}^3$ with $g(x) \ne \infty$, let $\lambda_g(x) := |\det Dg(x)|^{1/3} > 0$ be its local conformal scale factor, so $\lambda_{g_1 g_2}(x) = \lambda_{g_1}(g_2(x)) \lambda_{g_2}(x)$, $|g(x) - g(y)| = \lambda_g(x)^{1/2} \lambda_g(y)^{1/2} |x - y|$, and $\lambda_\iota(x) = |x|^{-2}$.

**Hypothesis (C) (Conformally covariant subsequential spin scaling limit).**
*There exist scales $r_k \to \infty$ ($r_k > 0$), normalizing constants $b_k > 0$, constants $c_\sigma > 0$ and $\Delta_\sigma > 0$, and continuous functions $S_n : \mathrm{Conf}_n(\mathbb{R}^3) \to \mathbb{R}$ ($n \ge 1$, with $S_0 := 1$) such that:*
- *(C1) (Convergence at separated points.) For every $n \ge 1$, every $(x_1, \dots, x_n) \in \mathrm{Conf}_n(\mathbb{R}^3)$, and every sequence of lattice tuples $(z_1^{(k)}, \dots, z_n^{(k)}) \in (\mathbb{Z}^3)^n$ with $z_j^{(k)} / r_k \to x_j$ for all $1 \le j \le n$,*

$$
\lim_{k \to \infty} b_k^n \left\langle \prod_{j=1}^n \sigma_{z_j^{(k)}} \right\rangle_{\beta_c} = S_n(x_1, \dots, x_n).
\tag{5.1}
$$

- *(C2) (Nontrivial two-point function.) $S_2(x, y) = c_\sigma |x - y|^{-2\Delta_\sigma}$ for all distinct $x, y \in \mathbb{R}^3$.*
- *(C3) (Möbius covariance.) For every $n \ge 1$, every $g \in \mathrm{M\ddot{o}b}(\mathbb{R}^3 \cup \{\infty\})$, and every $(x_1, \dots, x_n) \in \mathrm{Conf}_n(\mathbb{R}^3)$ with $g(x_j) \ne \infty$ for all $j$,*

$$
\left(\prod_{j=1}^n \lambda_g(x_j)^{\Delta_\sigma}\right) S_n\bigl(g(x_1), \dots, g(x_n)\bigr) = S_n(x_1, \dots, x_n).
\tag{5.2}
$$

Note that (C1) is equivalent to uniform convergence on every compact $K \subset \mathrm{Conf}_n(\mathbb{R}^3)$: if $\sup\{|b_k^n \langle \prod_j \sigma_{z_j} \rangle_{\beta_c} - S_n(z/r_k)| : z \in (\mathbb{Z}^3)^n,\, z/r_k \in K\}$ failed to tend to $0$, extracting a subsequence converging to some $x \in K$ (and setting $z_j^{(k)} := \lfloor r_k x_j \rfloor$ componentwise on the remaining indices) would contradict (5.1) and continuity of $S_n$. Immediately from (5.1), Lemma 2.1(1)–(2), and Lemma 2.2(2), each $S_n$ is symmetric and nonnegative, $S_n \equiv 0$ for odd $n$, and $S_{2m}(x_1, \dots, x_{2m}) \le \sum_\pi \prod_{\{a, b\} \in \pi} S_2(x_a, x_b)$ on $\mathrm{Conf}_{2m}(\mathbb{R}^3)$.

We also record two elementary Hilbert-space facts used below. First (*spectral-floor criterion*): if $A \ge 0$ is a self-adjoint operator on a real Hilbert space $\mathcal{K}$ with spectral measure $E_A$, $\mathcal{M} \subset \mathcal{K}$ is a closed subspace invariant under $s^A$ for all $s \in (0, 1]$, $\mathcal{S} \subset \mathcal{M}$ has dense linear span in $\mathcal{M}$, and for every $v \in \mathcal{S}$ there exists $C_v < \infty$ such that $\langle v, s^A v \rangle \le C_v s^\alpha$ for all $s \in (0, 1]$, then $\mathrm{spec}(A|_{\mathcal{M}}) \subset [\alpha, \infty)$. Indeed, for any $v \in \mathcal{S}$ and $\mu < \alpha$, $s^\mu \|E_A([0, \mu]) v\|^2 \le \langle v, s^A v \rangle \le C_v s^\alpha$; dividing by $s^\mu$ and letting $s \downarrow 0$ gives $E_A([0, \mu]) v = 0$, hence $E_A([0, \mu])|_{\mathcal{M}} = 0$ by linearity and continuity, and letting $\mu = \alpha - 1/j \uparrow \alpha$ yields $E_A([0, \alpha))|_{\mathcal{M}} = 0$ (with the convention $\mathrm{spec}(A|_{\{0\}}) = \emptyset$). Second (*smooth kernel differentiation*): if $U \subset \mathbb{R}^d$ is open, $U_0 \subset U$ is dense, $\Psi : U_0 \to \mathcal{K}$, and $\mathcal{K}_0(u, v) := \langle \Psi(u), \Psi(v) \rangle$ extends to a $C^\infty$ function on $U \times U$, then $\Psi$ extends uniquely to a $C^\infty$ map $U \to \mathcal{K}$ with $\langle \partial^\alpha \Psi(u), \partial^\beta \Psi(v) \rangle = \partial_u^\alpha \partial_v^\beta \mathcal{K}_0(u, v)$ for all multi-indices $\alpha, \beta$. Indeed, $\|\Psi(u_1) - \Psi(u_2)\|^2 = \mathcal{K}_0(u_1, u_1) + \mathcal{K}_0(u_2, u_2) - 2 \mathcal{K}_0(u_1, u_2)$ gives the unique continuous extension to $U$; for $q_h(u) := h^{-1}(\Psi(u + h e_j) - \Psi(u))$, the fundamental theorem of calculus gives $\langle q_h(u), q_{h'}(u') \rangle = \int_0^1 \int_0^1 (\partial_{u_j} \partial_{v_j} \mathcal{K}_0)(u + s h e_j, u' + t h' e_j)\, ds\, dt \to (\partial_{u_j} \partial_{v_j} \mathcal{K}_0)(u, u')$ as $h, h' \to 0$, so $q_h(u)$ converges in $\mathcal{K}$ to a continuous partial derivative $\partial_j \Psi(u)$ with smooth Gram kernel $\partial_{u_j} \partial_{v_j} \mathcal{K}_0$, and induction on $|\alpha|$ finishes.

Let $\mathcal{P}_0$ be the real vector space freely spanned by a vacuum symbol $|\Omega\rangle = |\emptyset\rangle$ ($n = 0$) and symbols $|X\rangle$ for $n \ge 1$ and $X = (x_1, \dots, x_n) \in \mathrm{Conf}_n(B_1^\times)$. Define a bilinear form on $\mathcal{P}_0$ by

$$
\bigl\langle |X\rangle, |Y\rangle \bigr\rangle
:= \left(\prod_{j=1}^m |y_j|^{-2\Delta_\sigma}\right) S_{n+m}\bigl(x_1, \dots, x_n, \iota(y_1), \dots, \iota(y_m)\bigr)
\tag{5.3}
$$

for $X \in \mathrm{Conf}_n(B_1^\times)$ and $Y \in \mathrm{Conf}_m(B_1^\times)$ (empty products equal $1$; note $|x_a| < 1 < |\iota(y_j)|$, so all $n + m$ arguments are distinct).

**Proposition 5.1 (Radial Hilbert space, dilation semigroup, and base spectral bounds).**
*Assume Hypothesis (C).*
1. *The form (5.3) is symmetric and positive semidefinite on $\mathcal{P}_0$. Let $\mathcal{H}$ be the real Hilbert space obtained by quotienting out null vectors and completing (still writing $|\Omega\rangle, |X\rangle$ for equivalence classes, with $\||\Omega\rangle\|_{\mathcal{H}} = 1$). For each $n \ge 1$, $X \mapsto |X\rangle$ is continuous from $\mathrm{Conf}_n(B_1^\times)$ to $\mathcal{H}$. Setting $\widetilde{\mathcal{D}}_0 := \mathbb{R} \oplus \bigoplus_{n=1}^\infty C_c^\infty(\mathrm{Conf}_n(B_1^\times))$ and $|F\rangle := \int_{\mathrm{Conf}_n(B_1^\times)} F(X) |X\rangle\, dX$ (Bochner integral, with $|c\rangle := c|\Omega\rangle$ for $n = 0$), the image $\mathcal{D}_0 \subset \mathcal{H}$ is dense in $\mathcal{H}$. If $2\Delta_\sigma < 3$, every tensor product $f_1 \otimes \dots \otimes f_n$ with $f_j \in C_c^\infty(B_1)$ defines a vector $|f_1 \otimes \dots \otimes f_n\rangle \in \mathcal{H}$ by cutting out a $\delta$-neighborhood of $\{0\}$ and the diagonals and letting $\delta \downarrow 0$, satisfying $\langle |f_1 \otimes \dots \otimes f_n\rangle, |g_1 \otimes \dots \otimes g_m\rangle \rangle_{\mathcal{H}} = \iint \prod_j f_j(x_j) \prod_\ell g_\ell(y_\ell) \langle |X\rangle, |Y\rangle \rangle\, dX\, dY$, and the span of $|\Omega\rangle$ and such vectors (already for $f_j \in C_c^\infty(B_1^\times)$) is dense in $\mathcal{H}$.*
2. *Spin flip $S |X\rangle := (-1)^n |X\rangle$ and the orthogonal action $U_g |X\rangle := |g X\rangle$ ($g \in O(3)$) extend to commuting orthogonal operators on $\mathcal{H}$, with $g \mapsto U_g$ strongly continuous, giving the orthogonal split $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$ into $S = \pm 1$ eigenspaces. For $s \in (0, 1]$, $T_s |X\rangle := s^{n\Delta_\sigma} |s X\rangle$ ($T_s |\Omega\rangle := |\Omega\rangle$) extends to a self-adjoint positive contraction on $\mathcal{H}$ commuting with $S$ and $U_g$, and there is a unique nonnegative self-adjoint operator $D$ on $\mathcal{H}$ such that $T_s = s^D := e^{(\log s) D}$ for all $s \in (0, 1]$, with $D|\Omega\rangle = 0$. (Passing to the complexification $\mathcal{H}_{\mathbb{C}} := \mathcal{H} \otimes_{\mathbb{R}} \mathbb{C}$ preserves $\mathrm{spec}(D)$, all spectral-subspace vanishing statements, and all eigenspace dimensions.)*
3. *The map $x \mapsto |x\rangle$ extends from $B_1^\times$ to a $C^\infty$ map $B_1 \to \mathcal{H}_-$ with Gram kernel $K(x, y) := c_\sigma (1 - 2 x \cdot y + |x|^2 |y|^2)^{-\Delta_\sigma}$. Setting $|\sigma\rangle := |0\rangle$, $\psi_i := \partial_{x_i} |x\rangle|_{x=0}$ ($i = 1, 2, 3$), and $\psi_{12} := \partial_{x_1} \partial_{x_2} |x\rangle|_{x=0}$, we have $|\sigma\rangle \in \ker(D - \Delta_\sigma)$ ($O(3)$-invariant, $\||\sigma\rangle\|_{\mathcal{H}}^2 = c_\sigma$), $\psi_i \in \ker(D - (\Delta_\sigma + 1))$ ($\|\psi_i\|_{\mathcal{H}}^2 = 2\Delta_\sigma c_\sigma$), and $\psi_{12} \in \ker(D - (\Delta_\sigma + 2))$ ($\|\psi_{12}\|_{\mathcal{H}}^2 = 4\Delta_\sigma(\Delta_\sigma + 1) c_\sigma$, with $(U_{\rho_1}, U_{\rho_2}, U_{\rho_3}, U_{\rho_{12}})$-eigenvalues $(-1, -1, +1, +1)$). Moreover, $\Delta_\sigma \ge 1/2$.*
4. *We have $\mathrm{spec}(D|_{\mathcal{H}_-}) \subset [\Delta_\sigma, \infty)$ and $\mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle}) \subset [2\Delta_\sigma, \infty) \subset [1, \infty)$.*

*Proof.* (1) Applying (5.2) with $g = \iota$ to $(X, \iota(Y))$ and using $|\iota(y_j)|^{-2\Delta_\sigma} = |y_j|^{2\Delta_\sigma}$ together with symmetry of $S_{n+m}$ gives $\langle |X\rangle, |Y\rangle \rangle = \langle |Y\rangle, |X\rangle \rangle$. For positive semidefiniteness, consider the Möbius map $\varphi(x) := -e_1 + \frac{2(x + e_1)}{|x + e_1|^2} = \frac{(1 - |x|^2, 2 x_2, 2 x_3)}{|x + e_1|^2}$ ($x \ne -e_1$), with $\lambda_\varphi(x) = \frac{2}{|x + e_1|^2}$. Since $\varphi(x) + e_1 = \frac{2(x + e_1)}{|x + e_1|^2}$ has squared norm $\frac{4}{|x + e_1|^2}$, $\varphi$ is an involution ($\varphi^2 = \mathrm{id}$). Direct algebra gives $|\varphi(x)|^2 = \frac{|x - e_1|^2}{|x + e_1|^2} = 1 - \frac{4 x_1}{|x + e_1|^2}$, so $\varphi$ maps $H_+ \setminus \{e_1\}$ bijectively onto $B_1^\times$. For $x \notin \{e_1, -e_1\}$, since $|\rho_1 x + e_1|^2 = |x - e_1|^2$, we have $\varphi(\rho_1 x) = \frac{|x + e_1|^2}{|x - e_1|^2} \varphi(x) = \iota(\varphi(x))$; hence $\varphi(\iota(y)) = \rho_1 \varphi(y)$ for all $y \in B_1^\times$. Furthermore, $|\iota(y) + e_1|^2 = |y|^{-2}(1 + 2 y_1 + |y|^2) = |y|^{-2} |y + e_1|^2$, so $\lambda_\varphi(\iota(y)) / \lambda_\varphi(y) = |y|^2$. Applying (5.2) with $g = \varphi$ to $(X, \iota(Y))$ (all points differ from $-e_1$) gives

$$
\bigl\langle |X\rangle, |Y\rangle \bigr\rangle
= \left(\prod_{x \in X} \lambda_\varphi(x)^{\Delta_\sigma}\right)
\left(\prod_{y \in Y} \lambda_\varphi(y)^{\Delta_\sigma}\right)
S_{n+m}\bigl(\varphi(X), \rho_1 \varphi(Y)\bigr).
$$

Given $\sum_{a=1}^N c_a |X_a\rangle \in \mathcal{P}_0$ ($X_a \in \mathrm{Conf}_{n_a}(B_1^\times)$), put $\tilde c_a := c_a \prod_{x \in X_a} \lambda_\varphi(x)^{\Delta_\sigma}$ and $W_a := \varphi(X_a) \in \mathrm{Conf}_{n_a}(H_+)$. For each $w \in H_+$, let $z^{(k)}(w) := (\lfloor r_k w_1 \rfloor, \lfloor r_k w_2 \rfloor, \lfloor r_k w_3 \rfloor)$. For $k$ sufficiently large, every $z^{(k)}(w)$ has first coordinate at least $1$, so $A_k := \sum_{a=1}^N \tilde c_a b_k^{n_a} \prod_{w \in W_a} \sigma_{z^{(k)}(w)}$ is supported in $\{z_1 \ge 0\}$ and $\langle A_k \cdot \rho_1 A_k \rangle_{\beta_c} \ge 0$ by Lemma 2.1(3). For every pair $(a, b)$, $(W_a, \rho_1 W_b) \in \mathrm{Conf}_{n_a + n_b}(\mathbb{R}^3)$ because $W_a \subset H_+$ and $\rho_1 W_b \subset \{w_1 < 0\}$. Letting $k \to \infty$ via (5.1) gives $\sum_{a, b} c_a c_b \langle |X_a\rangle, |X_b\rangle \rangle \ge 0$.

Continuity of $X \mapsto |X\rangle$ follows from $\||X\rangle - |X'\rangle\|_{\mathcal{H}}^2 = \langle |X\rangle, |X\rangle \rangle + \langle |X'\rangle, |X'\rangle \rangle - 2\langle |X\rangle, |X'\rangle \rangle \to 0$ as $X' \to X$ by continuity of $S_{2n}$. Hence the Bochner integral $|F\rangle$ is well-defined for $F \in C_c^\infty(\mathrm{Conf}_n(B_1^\times))$. Approximating each $X = (x_1, \dots, x_n) \in \mathrm{Conf}_n(B_1^\times)$ by $f_1 \otimes \dots \otimes f_n$ with smooth nonnegative approximate identities $f_j$ supported in pairwise disjoint balls around $x_j$ in $B_1^\times$ shows that both $\mathcal{D}_0$ and the span of such tensor products (with $|\Omega\rangle$) are dense in $\mathcal{H}$. For $X \in \mathrm{Conf}_n(B_1^\times)$, $Y \in \mathrm{Conf}_m(B_1^\times)$ with $n + m$ even, and $s \in (0, 1]$, Wick domination yields

$$
s^{n\Delta_\sigma} \bigl\langle |s X\rangle, |Y\rangle \bigr\rangle
\le \sum_\pi \prod_{\{a, b\} \in \pi} w_s(a, b),
\tag{5.4}
$$

where the factor $w_s(a, b)$ is $c_\sigma |x_a - x_b|^{-2\Delta_\sigma}$ for a pair inside $X$ (absorbing $s^{2\Delta_\sigma}$), $c_\sigma |y_a - y_b|^{-2\Delta_\sigma}$ for a pair inside $Y$ (since $|y_a| |y_b| |\iota(y_a) - \iota(y_b)| = |y_a - y_b|$), and $s^{\Delta_\sigma} K(s x_a, y_b)$ for a cross-pair (since $|y_b| |s x_a - \iota(y_b)| = (1 - 2 s x_a \cdot y_b + s^2 |x_a|^2 |y_b|^2)^{1/2} \ge 1 - |x_a| |y_b|$). When $2\Delta_\sigma < 3$ and $\mathrm{supp}\, f_j \subset B_R$ ($R < 1$), $|z|^{-2\Delta_\sigma} \in L^1(B_{2R})$ and $K(x, y) \le c_\sigma (1 - R^2)^{-2\Delta_\sigma}$ on $B_R \times B_R$, so setting $s = 1$ in (5.4) shows $\prod_j |f_j(x_j)| \prod_\ell |f_\ell(y_\ell)| \langle |X\rangle, |Y\rangle \rangle \in L^1(B_R^n \times B_R^n)$. Multiplying $\prod_j f_j(x_j)$ by smooth cutoffs $\chi_\delta \in C_c^\infty(\mathrm{Conf}_n(B_1^\times))$ with $0 \le \chi_\delta \le 1$ tending to $1$ on $\mathrm{Conf}_n(B_R^\times)$ as $\delta \downarrow 0$, dominated convergence shows the resulting vectors are Cauchy in $\mathcal{H}$ and their limit $|f_1 \otimes \dots \otimes f_n\rangle$ satisfies the stated inner-product formula (independent of the choice of $\chi_\delta$).

(2) Because $S_{n+m} = 0$ for odd $n + m$, $S$ preserves (5.3) and splits $\mathcal{H} = \mathcal{H}_+ \oplus \mathcal{H}_-$. Because every $g \in O(3)$ commutes with $\iota$, preserves $|\cdot|$, and preserves $S_{n+m}$ by (5.2), $U_g$ extends to an orthogonal operator on $\mathcal{H}$; continuity of $g \mapsto |g X\rangle$ and $\|U_g\| = 1$ give strong continuity. For $s \in (0, 1]$, applying (5.2) with the dilation $z \mapsto s^{-1} z$ to $(s X, \iota(Y))$ and noting $s^{-1} \iota(y) = \iota(s y)$ and $s^{-\Delta_\sigma} |y|^{-2\Delta_\sigma} = s^{\Delta_\sigma} |s y|^{-2\Delta_\sigma}$ gives $\langle T_s |X\rangle, |Y\rangle \rangle = \langle |X\rangle, T_s |Y\rangle \rangle$. Clearly $T_s T_t = T_{st}$, $T_1 = I$, and $\langle \psi, T_s \psi \rangle = \langle T_{\sqrt{s}} \psi, T_{\sqrt{s}} \psi \rangle \ge 0$. For any $\psi \in \mathcal{P}_0$, (5.4) yields $C_\psi := \sup_{u \in (0, 1]} \|T_u \psi\|_{\mathcal{H}} < \infty$ (since $\|T_u \psi\|_{\mathcal{H}}^2 = \langle T_{u^2} \psi, \psi \rangle$). Iterating $\|T_s \psi\|_{\mathcal{H}}^2 = \langle \psi, T_{s^2} \psi \rangle \le \|\psi\|_{\mathcal{H}} \|T_{s^2} \psi\|_{\mathcal{H}}$ gives $\|T_s \psi\|_{\mathcal{H}} \le \|\psi\|_{\mathcal{H}}^{1 - 2^{-r}} C_\psi^{2^{-r}} \to \|\psi\|_{\mathcal{H}}$ as $r \to \infty$. Thus $T_s$ preserves null vectors and extends to a self-adjoint contraction with $0 \le T_s \le I$, commuting with $S$ and $U_g$. Since $s \mapsto s^{n\Delta_\sigma} |s X\rangle$ is continuous on $(0, 1]$, $\tau \mapsto T_{e^{-\tau}}$ ($\tau \ge 0$) is strongly continuous. If $T_{e^{-1}} v = 0$, then $\|T_{e^{-1/2}} v\|_{\mathcal{H}}^2 = \langle v, T_{e^{-1}} v \rangle = 0$, and iterating gives $T_{e^{-2^{-r}}} v = 0 \to v$, so $\ker T_{e^{-1}} = \{0\}$. By the spectral theorem for $T_{e^{-1}}$, $D := -\log T_{e^{-1}}$ is a nonnegative self-adjoint operator on $\mathcal{H}$; uniqueness of positive square roots gives $T_{e^{-\tau}} = e^{-\tau D}$ for all dyadic rationals $\tau \ge 0$, and strong continuity extends this to all $\tau \ge 0$ (uniqueness of $D$ follows from $e^{-D} = T_{e^{-1}}$).

(3) For $x, y \in B_1^\times$, $\langle |x\rangle, |y\rangle \rangle = K(x, y)$, which is $C^\infty$ on $B_1 \times B_1$ since $1 - 2 x \cdot y + |x|^2 |y|^2 \ge (1 - |x||y|)^2 > 0$. By smooth kernel differentiation, $x \mapsto |x\rangle$ extends to a $C^\infty$ map $B_1 \to \mathcal{H}_-$. Differentiating $s^D |x\rangle = s^{\Delta_\sigma} |s x\rangle$ and $U_g |x\rangle = |g x\rangle$ at $x = 0$ yields $s^D |\sigma\rangle = s^{\Delta_\sigma} |\sigma\rangle$, $s^D \psi_i = s^{\Delta_\sigma + 1} \psi_i$, $s^D \psi_{12} = s^{\Delta_\sigma + 2} \psi_{12}$, $O(3)$-invariance of $|\sigma\rangle$, and the stated reflection eigenvalues of $\psi_{12}$. Expanding $K(x, y)/c_\sigma = (1 + u)^{-\Delta_\sigma} = 1 - \Delta_\sigma u + \frac{1}{2}\Delta_\sigma(\Delta_\sigma + 1) u^2 + O((|x| + |y|)^6)$ with $u = -2 x \cdot y + |x|^2 |y|^2$ gives $K(0, 0) = c_\sigma$, $\partial_{x_i} \partial_{y_i} K(0, 0) = 2\Delta_\sigma c_\sigma$, $\partial_{x_1} \partial_{x_2} \partial_{y_1} \partial_{y_2} K(0, 0) = 4\Delta_\sigma(\Delta_\sigma + 1) c_\sigma$, and (using $\Delta_x \Delta_y (|x|^2 |y|^2) = 36$ and $\Delta_x \Delta_y ((x \cdot y)^2) = 12$)

$$
0 \le \left\| \sum_{i=1}^3 \partial_{x_i}^2 |x\rangle\Big|_{x=0} \right\|_{\mathcal{H}}^2
= \Delta_x \Delta_y K(0, 0)
= c_\sigma \bigl(24 \Delta_\sigma(\Delta_\sigma + 1) - 36 \Delta_\sigma\bigr)
= 12 c_\sigma \Delta_\sigma (2\Delta_\sigma - 1).
$$

Since $c_\sigma > 0$ and $\Delta_\sigma > 0$, this implies $\Delta_\sigma \ge 1/2$ (recovering the 3D scalar unitarity bound of [Eva67] and [Min98, Eq. (2.58)]).

(4) For $X \in \mathrm{Conf}_n(B_1^\times)$ with $n$ odd, every pairing $\pi$ in (5.4) (with $Y = X$) contains at least one cross-pair, so $\langle |X\rangle, s^D |X\rangle \rangle \le C_X s^{\Delta_\sigma}$ for all $s \in (0, 1]$. The spectral-floor criterion gives $\mathrm{spec}(D|_{\mathcal{H}_-}) \subset [\Delta_\sigma, \infty)$, so $\|s^D|_{\mathcal{H}_-}\| \le s^{\Delta_\sigma}$.

For the even sector (cf. [Hua26, Lemma 35.3]), work on $\mathcal{H}^{\otimes 4}$ with replicas $1, 2, 3, 4$ corresponding to $(00, 01, 10, 11)$ in Theorem 3.1(3)(d), so $\gamma_1$ swaps $(1 \leftrightarrow 3, 2 \leftrightarrow 4)$ and $\gamma_2$ swaps $(1 \leftrightarrow 2, 3 \leftrightarrow 4)$. For $X = (x_1, \dots, x_n) \in \mathrm{Conf}_n(B_1^\times)$ and $i = (i_1, \dots, i_n) \in \{0, 1, 2, 3\}^n$, define $|u_{X, i}\rangle \in \mathcal{H}^{\otimes 4}$ by expanding $\prod_{r=1}^n \sum_{a=1}^4 (H_4)_{i_r, a} \sigma^{(a)}(x_r)$ into $4^n$ elementary tensors $|X^{(1)}\rangle \otimes |X^{(2)}\rangle \otimes |X^{(3)}\rangle \otimes |X^{(4)}\rangle$ (where $X^{(a)}$ collects the points $x_r$ assigned to replica $a$, and $(H_4)_{c, a}$ indexes rows by $c \in \{0, 1, 2, 3\}$ and columns by $a \in \{1, 2, 3, 4\}$). For any two such vectors $|u_{X, i}\rangle, |u_{Y, j}\rangle$, we have $(X, \iota(Y)) \in \mathrm{Conf}_{n+m}(\mathbb{R}^3)$; rounding each point $w \in X \cup \iota(Y)$ to $\lfloor r_k w \rfloor \in \mathbb{Z}^3$ componentwise, multiplying by $b_k^{n+m} \prod_{y \in Y} |y|^{-2\Delta_\sigma} > 0$, and applying Theorem 3.1(3)(d), replica independence, and (5.1) gives $\langle |u_{X, i}\rangle, |u_{Y, j}\rangle \rangle_{\mathcal{H}^{\otimes 4}} \ge 0$.

Let $S_a$ be spin flip on replica $a$, $S_{ab} := S_a S_b$, and $S_{\mathrm{tot}} := S_1 S_2 S_3 S_4$. Direct inspection of (1.2) shows that on $(u_0, u_1, u_2, u_3)$,

$$
\begin{aligned}
S_{12} &: (u_0, u_1, u_2, u_3) \mapsto (-u_1, -u_0, u_3, u_2), \\
S_{13} &: (u_0, u_1, u_2, u_3) \mapsto (-u_2, u_3, -u_0, u_1), \\
S_{14} &: (u_0, u_1, u_2, u_3) \mapsto (u_3, -u_2, -u_1, u_0).
\end{aligned}
\tag{5.5}
$$

If $w = |u_{X, i}\rangle$ has $(S_{\mathrm{tot}}, \gamma_1, \gamma_2)$-charge $(0, 1, 1)$ and $n_c$ counts the occurrences of $c$ in $i$, then $n_0 + n_1 \equiv n_2 + n_3 \equiv 1$, $n_0 + n_2 \equiv n_1 + n_3 \equiv 1$, and $n_1 + n_2 \equiv 0 \pmod 2$. Hence each $h \in \mathcal{G}_4 := \{I, -S_{12}, -S_{13}, S_{14}\}$ maps $w$ to a four-copy $u$-monomial with coefficient $+1$. Put $P_G := \frac{1}{4}(I - S_{12} - S_{13} + S_{14})$. Since each $h \in \mathcal{G}_4$ is orthogonal and commutes with $(s^D)^{\otimes 4}$, and $(s^D)^{\otimes 4} |u_{X, j}\rangle = s^{n\Delta_\sigma} |u_{s X, j}\rangle$, dropping the $12$ nonnegative off-diagonal terms in $16 \langle P_G w, (s^D)^{\otimes 4} P_G w \rangle = \sum_{h, h' \in \mathcal{G}_4} \langle h w, (s^D)^{\otimes 4} h' w \rangle$ gives $\langle w, (s^D)^{\otimes 4} w \rangle \le 4 \langle P_G w, (s^D)^{\otimes 4} P_G w \rangle$. On $\{S_{\mathrm{tot}} = +1\}$, we have $S_{12} S_{13} = S_{23} = S_{14}$, so $P_G = \frac{1}{4}(I - S_{12})(I - S_{13})$ is the orthogonal projector onto the $(S_1, S_2, S_3, S_4) \in \{(+1, -1, -1, +1), (-1, +1, +1, -1)\}$ subspace, namely $(\mathcal{H}_+ \otimes \mathcal{H}_- \otimes \mathcal{H}_- \otimes \mathcal{H}_+) \oplus (\mathcal{H}_- \otimes \mathcal{H}_+ \otimes \mathcal{H}_+ \otimes \mathcal{H}_-)$. There $\|(s^D)^{\otimes 4}\| \le \|s^D|_{\mathcal{H}_+}\|^2 \|s^D|_{\mathcal{H}_-}\|^2 \le s^{2\Delta_\sigma}$, so $\langle w, (s^D)^{\otimes 4} w \rangle \le 4 \|w\|^2 s^{2\Delta_\sigma}$.

Now let $X \in \mathrm{Conf}_n(B_1^\times)$ with $n \ge 2$ even, set $v := |X\rangle - \langle |\Omega\rangle, |X\rangle \rangle |\Omega\rangle \in \mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle$, and write $\Omega := |\Omega\rangle$ and $J(u) := -u \otimes \Omega \otimes \Omega \otimes \Omega + \Omega \otimes u \otimes \Omega \otimes \Omega + \Omega \otimes \Omega \otimes u \otimes \Omega - \Omega \otimes \Omega \otimes \Omega \otimes u$. Since $J(\Omega) = 0$, we have $J(v) = J(|X\rangle)$, which has $(S_{\mathrm{tot}}, \gamma_1, \gamma_2)$-charge $(0, 1, 1)$. Inverting (1.2) via $H_4^T$ and applying the charge-$(0, 1, 1)$ projector writes $J(v) = \sum_{r=1}^M c_r w_r$ as a finite linear combination of charge-$(0, 1, 1)$ monomials $w_r = |u_{X, i^{(r)}}\rangle$. Since $v \perp \Omega$ and $s^D \Omega = \Omega$, Cauchy–Schwarz for $(s^D)^{\otimes 4} \ge 0$ gives

$$
4 \langle v, s^D v \rangle_{\mathcal{H}}
= \bigl\langle J(v), (s^D)^{\otimes 4} J(v) \bigr\rangle_{\mathcal{H}^{\otimes 4}}
\le \left(\sum_{r=1}^M |c_r| \bigl\langle w_r, (s^D)^{\otimes 4} w_r \bigr\rangle^{1/2}\right)^2
\le 4 \left(\sum_{r=1}^M |c_r| \|w_r\|\right)^2 s^{2\Delta_\sigma}.
$$

Since such vectors $v$ have dense linear span in $\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle$, the spectral-floor criterion yields $\mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle}) \subset [2\Delta_\sigma, \infty) \subset [1, \infty)$. $\square$

### 5.2. Continuous-spectrum conformal unitarity and $O(3)$ branching

For $\ell \in \mathbb{Z}_{\ge 0}$, let $\mathrm{STT}_\ell \subset (\mathbb{R}^3)^{\otimes \ell}$ be the $(2\ell + 1)$-dimensional real space of symmetric traceless tensors of rank $\ell$ (with $\mathrm{STT}_0 := \mathbb{R}$), with standard Euclidean inner product $\langle T, T' \rangle$, orthogonal $SO(3)$ action $g \cdot (e_{i_1} \otimes \dots \otimes e_{i_\ell}) = (g e_{i_1}) \otimes \dots \otimes (g e_{i_\ell})$, and $SO(3)$-equivariant orthogonal projection $\Pi_\ell : (\mathbb{R}^3)^{\otimes \ell} \to \mathrm{STT}_\ell$. Because each $\mathrm{STT}_\ell$ is absolutely irreducible over $\mathbb{R}$, the Peter–Weyl theorem decomposes $\mathcal{H}$ orthogonally as $\mathcal{H} = \bigoplus_{z \in \{+, -\}} \bigoplus_{\ell = 0}^\infty \bigoplus_{\pi \in \{+, -\}} \mathcal{H}_{z, \ell, \pi}$, where $S = z 1$, $U_P = \pi 1$ (identifying $\pm$ with $\pm 1$), and the spin-$\ell$ orthogonal projector is $Q_\ell w := (2\ell + 1) \int_{SO(3)} \mathrm{tr}_{\mathrm{STT}_\ell}(g) U_g w\, dg$ (normalized Haar measure $dg$). Each $\mathcal{H}_{z, \ell, \pi}$ is $O(3)$-invariant and reduces $D$. Write $\mathcal{H}_z^{--} := \{u \in \mathcal{H}_z : U_{\rho_1} u = U_{\rho_2} u = -u\}$ and, for $s_3, s_{12} \in \{+, -\}$, write $\mathcal{H}_z^{-- s_3 s_{12}} := \{u \in \mathcal{H}_z^{--} : U_{\rho_3} u = s_3 u,\, U_{\rho_{12}} u = s_{12} u\}$ (well-defined because $\rho_{12}$ swaps $\rho_1$ and $\rho_2$ and commutes with $\rho_3$).

**Lemma 5.2 (Conformal generators, continuous-spectrum unitarity, and $O(3)$ branching).**
*Assume Hypothesis (C).*
1. *For each smooth vector field $v$ and scalar $w$ on $\mathbb{R}^3$, define $X_{v, w} : \widetilde{\mathcal{D}}_0 \to \widetilde{\mathcal{D}}_0$ to vanish on the $n = 0$ summand and act on $F \in C_c^\infty(\mathrm{Conf}_n(B_1^\times))$ by $(X_{v, w} F)(X) := \sum_{r=1}^n \bigl(\Delta_\sigma w(x_r) F(X) - \sum_{k=1}^3 \partial_{x_{r, k}}(v_k(x_r) F(X))\bigr)$. Setting $P_i$ ($v = e_i, w = 0$), $K_i$ ($v_k = 2 x_i x_k - |x|^2 \delta_{ik}, w = 2 x_i$), $D_0$ ($v = x, w = 1$), and $J_{ij}$ ($v = x_j e_i - x_i e_j, w = 0$) for $i, j \in \{1, 2, 3\}$, these descend to well-defined linear operators $\mathcal{D}_0 \to \mathcal{D}_0$ preserving $\mathcal{D}_0 \cap \mathcal{H}_\pm$. We have $\mathcal{D}_0 \subset \mathrm{dom}(D)$ with $D|_{\mathcal{D}_0} = D_0$, $e^{-\tau D} \mathcal{D}_0 \subset \mathcal{D}_0$ ($\tau \ge 0$), $[K_i, P_j] = 2 \delta_{ij} D - 2 J_{ij}$ on $\mathcal{D}_0$, $\langle P_i u, v \rangle_{\mathcal{H}} = \langle u, K_i v \rangle_{\mathcal{H}}$ for all $u, v \in \mathcal{D}_0$, $U_g K_i U_g^{-1} = \sum_{k=1}^3 g_{ki} K_k$ and $U_g P_i U_g^{-1} = \sum_{k=1}^3 g_{ki} P_k$ for all $g \in O(3)$, and for every Borel set $I \subset \mathbb{R}$, all $u, v \in \mathcal{D}_0$, and $(X, X^\sharp, b) \in \{(P_i, K_i, +1), (K_i, P_i, -1)\}$,*

$$
\langle X^\sharp u, E_D(I) v \rangle_{\mathcal{H}} = \langle u, E_D(I + b) X v \rangle_{\mathcal{H}}.
\tag{5.6}
$$

2. *For every $\ell \ge 1$, every $SO(3)$-equivariant linear map $v : \mathrm{STT}_\ell \to \mathcal{D}_0 \cap \mathcal{H}_{z, \ell, \pi}$ (with $v_{i_1 \dots i_\ell} := v(\Pi_\ell(e_{i_1} \otimes \dots \otimes e_{i_\ell}))$), and every bounded Borel set $I \subset \mathbb{R}$,*

$$
\begin{aligned}
\sum_{i_2, \dots, i_\ell = 1}^3 \left\| E_D(I + 1) \sum_{j=1}^3 P_j v_{j i_2 \dots i_\ell} \right\|_{\mathcal{H}}^2
&= \sum_{i_2, \dots, i_\ell = 1}^3 \sum_{i, j = 1}^3 \bigl\langle K_j v_{i i_2 \dots i_\ell}, E_D(I - 1) K_i v_{j i_2 \dots i_\ell} \bigr\rangle_{\mathcal{H}} \\
&\quad + 2 \sum_{i_1, \dots, i_\ell = 1}^3 \bigl\langle v_{i_1 \dots i_\ell}, E_D(I)\bigl(D - (\ell + 1)\bigr) v_{i_1 \dots i_\ell} \bigr\rangle_{\mathcal{H}}.
\end{aligned}
\tag{5.7}
$$

   *Consequently, for all $\ell \ge 1$ and $\pi \in \{+, -\}$,*

$$
E_D\bigl([0, \ell + 1)\bigr) \mathcal{H}_{+, \ell, \pi} = \{0\},
\qquad
E_D\bigl([0, \min(\Delta_\sigma + \ell, \ell + 1))\bigr) \mathcal{H}_{-, \ell, \pi} = \{0\}.
\tag{5.8}
$$

3. *For the irreducible $O(3)$ representations $\ell^\pi$ of spin $\ell \in \{0, 1, 2\}$, the multiplicities of the four $(U_{\rho_3}, U_{\rho_{12}})$-characters inside $\{\rho_1 = \rho_2 = -1\}$ (where $P = \rho_3$) are: $0^+$ and $1^-$ have multiplicity $0$ in all four; $0^-$ has multiplicity $1$ in $(----)$ and $0$ elsewhere; $1^+$ has multiplicity $1$ in $(--+-)$ and $0$ elsewhere; $2^+$ has multiplicity $1$ in $(--++)$ and $0$ elsewhere; and $2^-$ has multiplicity $1$ in $(---+)$ and $(----)$ and $0$ elsewhere. In particular, $\mathcal{H}_z^{--++} \subset \bigoplus_{\ell = 2}^\infty \mathcal{H}_{z, \ell, +}$ and $\mathcal{H}_{z, 0, -} \subset \mathcal{H}_z^{----} \subset \mathcal{H}_z^{--}$ for $z \in \{+, -\}$.*

*Proof.* (1) For $g \in \mathrm{M\ddot{o}b}(\mathbb{R}^3 \cup \{\infty\})$ and $F \in C_c^\infty(\mathrm{Conf}_n(B_1^\times))$ with $g(\mathrm{supp}\, F) \subset \mathrm{Conf}_n(B_1^\times)$, define $(U_g F)(Y) := F(g^{-1}(Y)) \prod_{r=1}^n \lambda_g(g^{-1}(y_r))^{\Delta_\sigma - 3} \in C_c^\infty(\mathrm{Conf}_n(B_1^\times))$ (and $U_g c := c$ for $n = 0$). Substituting $y_r = g(x_r)$ ($dx_r = \lambda_g(x_r)^{-3} dy_r$) gives $|U_g F\rangle = \int F(X) \bigl(\prod_{r=1}^n \lambda_g(x_r)^{\Delta_\sigma}\bigr) |g(X)\rangle\, dX$. If $G \in C_c^\infty(\mathrm{Conf}_m(B_1^\times))$ and $h := \iota g^{-1} \iota$ satisfies $h(\mathrm{supp}\, G) \subset \mathrm{Conf}_m(B_1^\times)$, then $g^{-1} \circ \iota = \iota \circ h$ gives $\lambda_{g^{-1}}(\iota(y)) \lambda_\iota(y) = \lambda_\iota(h(y)) \lambda_h(y)$, so applying (5.2) with $g^{-1}$ to $(g(X), \iota(Y))$ and integrating yields $\langle |U_g F\rangle, |G\rangle \rangle_{\mathcal{H}} = \langle |F\rangle, |U_{\iota g^{-1} \iota} G\rangle \rangle_{\mathcal{H}}$.

For a smooth one-parameter Möbius family $g_\varepsilon$ with $g_0 = \mathrm{id}$, $g_\varepsilon(x) = x + \varepsilon v(x) + O(\varepsilon^2)$, and $\lambda_{g_\varepsilon}(x) = 1 + \varepsilon w(x) + O(\varepsilon^2)$ (so $\mathrm{div}\, v = \left.\frac{d}{d\varepsilon}\right|_0 \det Dg_\varepsilon = 3 w$), we have $\varepsilon^{-1}(U_{g_\varepsilon} F - F) \to X_{v, w} F$ uniformly as $\varepsilon \to 0$ with support inside a fixed compact subset of $\mathrm{Conf}_n(B_1^\times)$; since $Y \mapsto |Y\rangle$ is bounded there, $\varepsilon^{-1}(|U_{g_\varepsilon} F\rangle - |F\rangle) \to |X_{v, w} F\rangle$ in $\mathcal{H}$. Take: $t_{\varepsilon, i}(x) := x + \varepsilon e_i$ (giving $P_i$); $k_{\varepsilon, i}(x) := (\iota t_{-\varepsilon, i} \iota)(x) = \frac{x - \varepsilon |x|^2 e_i}{1 - 2\varepsilon x_i + \varepsilon^2 |x|^2}$, which has $v_k = 2 x_i x_k - |x|^2 \delta_{ik}$ and $\lambda_{k_{\varepsilon, i}}(x) = (1 - 2\varepsilon x_i + \varepsilon^2 |x|^2)^{-1} = 1 + 2\varepsilon x_i + O(\varepsilon^2)$ (giving $K_i$); $d_\varepsilon(x) := e^\varepsilon x$ (giving $D_0$, with $\iota d_{-\varepsilon} \iota = d_\varepsilon$); and $R_{ij}(\varepsilon) := \exp(\varepsilon(E_{ij} - E_{ji})) \in SO(3)$, where $(E_{ij} - E_{ji}) e_k = \delta_{jk} e_i - \delta_{ik} e_j$ (giving $J_{ij}$, with $\iota R_{ij}(-\varepsilon) \iota = R_{ij}(-\varepsilon)$). Differentiating the finite-$\varepsilon$ adjointness identity at $\varepsilon = 0$ gives $\langle |X F\rangle, |G\rangle \rangle_{\mathcal{H}} = \langle |F\rangle, |X^\sharp G\rangle \rangle_{\mathcal{H}}$ with $P_i^\sharp = K_i$, $K_i^\sharp = P_i$, $D_0^\sharp = D_0$, and $J_{ij}^\sharp = -J_{ij}$. Because $\mathcal{D}_0$ is dense in $\mathcal{H}$, $|F\rangle = 0$ forces $|X F\rangle = 0$, so all four families descend to $\mathcal{D}_0 \to \mathcal{D}_0$ (preserving $\mathcal{H}_\pm$ since they preserve $n$). For $\tau \ge 0$, $e^{-\tau D} |F\rangle = |U_{d_{-\tau}} F\rangle \in \mathcal{D}_0$, and $\tau^{-1}(|F\rangle - e^{-\tau D} |F\rangle) \to |D_0 F\rangle$ in $\mathcal{H}$ as $\tau \downarrow 0$, so $|F\rangle \in \mathrm{dom}(D)$ and $D|F\rangle = |D_0 F\rangle$.

On a single slot, $X_{v, w}$ is the formal transpose $L_{v, w}^t$ of $L_{v, w} := v \cdot \nabla + \Delta_\sigma w$, so $[L_1^t, L_2^t] = -[L_1, L_2]^t$. Computing $[L_{K_i}, L_{P_j}] = -[\partial_j, (2 x_i x_k - |x|^2 \delta_{ik})\partial_k + 2\Delta_\sigma x_i] = -2\delta_{ij}(x \cdot \nabla + \Delta_\sigma) + 2(x_j \partial_i - x_i \partial_j) = -2\delta_{ij} L_{D_0} + 2 L_{J_{ij}}$ (and noting distinct slots commute) yields $[K_i, P_j] = 2\delta_{ij} D - 2 J_{ij}$. For $g \in O(3)$, differentiating $g t_{\varepsilon, i} g^{-1}(x) = x + \varepsilon g e_i$ and $g k_{\varepsilon, i} g^{-1} = \iota (g t_{-\varepsilon, i} g^{-1}) \iota$ at $\varepsilon = 0$ (using $g e_i = \sum_k g_{ki} e_k$) gives the $O(3)$ covariance of $P_i$ and $K_i$.

For $\tau \ge 0$, $t_{\varepsilon, i} \circ d_{-\tau} = d_{-\tau} \circ t_{\varepsilon e^\tau, i}$ and $k_{\varepsilon, i} \circ d_{-\tau} = d_{-\tau} \circ k_{\varepsilon e^{-\tau}, i}$; differentiating at $\varepsilon = 0$ gives $X e^{-\tau D} v = e^{b \tau} e^{-\tau D} X v$ for $v \in \mathcal{D}_0$ and $(X, b) \in \{(P_i, +1), (K_i, -1)\}$. Thus for all $u, v \in \mathcal{D}_0$ and $\tau \ge 0$, $\langle X^\sharp u, e^{-\tau D} v \rangle_{\mathcal{H}} = e^{b \tau} \langle u, e^{-\tau D} X v \rangle_{\mathcal{H}}$. Define the finite signed Borel measures $\mu_1(I) := \langle X^\sharp u, E_D(I) v \rangle_{\mathcal{H}}$ and $\mu_2(I) := \langle u, E_D(I + b) X v \rangle_{\mathcal{H}}$; both are supported in $[-1, \infty)$ (since $D \ge 0$ and $|b| = 1$) and satisfy $\int_{[-1, \infty)} e^{-k(\lambda + 1)}\, d\mu_1(\lambda) = \int_{[-1, \infty)} e^{-k(\lambda + 1)}\, d\mu_2(\lambda)$ for every integer $k \ge 0$. Pushing forward along the homeomorphism $\lambda \mapsto e^{-(\lambda + 1)}$ from $[-1, \infty)$ onto $(0, 1] \subset [0, 1]$, Weierstrass approximation and the Riesz representation theorem imply $\mu_1 = \mu_2$, proving (5.6).

(2) For any $u, w \in \mathcal{D}_0$ and bounded Borel $I \subset \mathbb{R}$, applying (5.6) to $(K_i, P_i, -1)$ on $I + 1$, then $[K_i, P_j] = 2\delta_{ij} D - 2 J_{ij}$, and then (5.6) to $(P_j, K_j, +1)$ on $I - 1$ gives

$$
\langle P_i u, E_D(I + 1) P_j w \rangle_{\mathcal{H}}
= \langle K_j u, E_D(I - 1) K_i w \rangle_{\mathcal{H}}
+ 2 \delta_{ij} \langle u, E_D(I) D w \rangle_{\mathcal{H}}
- 2 \langle u, E_D(I) J_{ij} w \rangle_{\mathcal{H}}.
\tag{5.9}
$$

Given an $SO(3)$-equivariant map $v : \mathrm{STT}_\ell \to \mathcal{D}_0 \cap \mathcal{H}_{z, \ell, \pi}$ ($\ell \ge 1$), the components $v_{k_1 \dots k_\ell}$ are symmetric and traceless, and differentiating $U_{R_{ij}(\varepsilon)} v(T) = v(R_{ij}(\varepsilon) \cdot T)$ at $\varepsilon = 0$ gives $J_{ij} v_{k_1 \dots k_\ell} = \sum_{r=1}^\ell (\delta_{j, k_r} v_{k_1 \dots i \dots k_\ell} - \delta_{i, k_r} v_{k_1 \dots j \dots k_\ell})$. Setting $k_1 = j$, $(k_2, \dots, k_\ell) = (i_2, \dots, i_\ell)$, and summing over $j = 1, 2, 3$, the $r = 1$ term yields $(3 - 1) v_{i i_2 \dots i_\ell} = 2 v_{i i_2 \dots i_\ell}$, and each $r \in \{2, \dots, \ell\}$ yields $v_{i_r i_2 \dots i \dots i_\ell} - \delta_{i, i_r} \sum_j v_{j i_2 \dots j \dots i_\ell} = v_{i i_2 \dots i_\ell}$ by symmetry and tracelessness. Hence $\sum_{j=1}^3 J_{ij} v_{j i_2 \dots i_\ell} = (\ell + 1) v_{i i_2 \dots i_\ell}$. Summing (5.9) with $u = v_{i i_2 \dots i_\ell}$ and $w = v_{j i_2 \dots i_\ell}$ yields (5.7).

Moreover, for any $w \in \mathcal{D}_0 \cap \mathcal{H}_z$ with $U_P w = \pi w$ and any $T_0 \in \mathrm{STT}_\ell$, the map $v_{T_0}(T) := (2\ell + 1) \int_{SO(3)} \langle T, g \cdot T_0 \rangle U_g w\, dg$ is $SO(3)$-equivariant and lands in $\mathcal{D}_0 \cap \mathcal{H}_{z, \ell, \pi}$ (since $SO(3)$ is compact and acts smoothly on $\mathrm{Conf}_n(B_1^\times)$, and $Q_\ell v_{T_0}(T) = v_{T_0}(T)$ by Schur orthogonality). Summing $v_{T_0}(T_0)$ over an orthonormal basis of $\mathrm{STT}_\ell$ recovers $Q_\ell w$, so such multiplets have dense linear span in $\mathcal{H}_{z, \ell, \pi}$. Furthermore, $e_i \otimes T \mapsto K_i v(T)$ is an $SO(3)$-equivariant map from $\mathbb{R}^3 \otimes \mathrm{STT}_\ell$ into $\mathcal{D}_0 \cap \mathcal{H}_z$ reversing $U_P$ (as $U_P K_i U_P^{-1} = -K_i$); by the Clebsch–Gordan decomposition $\mathbb{R}^3 \otimes \mathrm{STT}_\ell \cong \mathrm{STT}_{\ell - 1} \oplus \mathrm{STT}_\ell \oplus \mathrm{STT}_{\ell + 1}$ ($\ell \ge 1$), every $K_i v(T)$ lies in $\bigoplus_{\ell' = \ell - 1}^{\ell + 1} \mathcal{H}_{z, \ell', -\pi}$ (and for $\ell = 0$, in $\mathcal{H}_{z, 1, -\pi}$). Also $\langle |\Omega\rangle, K_i v(T) \rangle_{\mathcal{H}} = \langle P_i |\Omega\rangle, v(T) \rangle_{\mathcal{H}} = 0$.

We now prove (5.8) by induction on $m \ge 1$ (extending the classical 3D conformal unitarity bounds of [Eva67] and [Min98, Eqs. (2.42)–(2.44)]—cf. [Mac77] in four dimensions and [Hua26, Section 35.4] for discrete spectrum—to an arbitrary spectrum of $D$). Set $\alpha_0^+ := 1$, $\alpha_m^+ := m + 1$, and $\alpha_0^- := \Delta_\sigma$, $\alpha_m^- := \min(\Delta_\sigma + m, m + 1)$, so $\alpha_m^z = \min(\alpha_{m-1}^z + 1, m + 1)$ for all $m \ge 1$. Assume that for all $\ell \ge m$ and any multiplet $v$ as above, $E_D((-\infty, \alpha_{m-1}^z)) K_i v(T) = 0$: for $m = 1$ this holds by Proposition 5.1(4) (and $K_i v(T) \perp |\Omega\rangle$ when $z = +$); for $m \ge 2$ it holds by the induction hypothesis $E_D([0, \alpha_{m-1}^z)) \mathcal{H}_{z, \ell', \pi'} = \{0\}$ for all $\ell' \ge m - 1$, since $K_i v(T)$ has spins $\ell' \ge \ell - 1 \ge m - 1$. Then for any $b \in (0, \alpha_m^z)$, setting $I := [0, b]$ gives $I - 1 \subset (-\infty, \alpha_{m-1}^z)$, so the first sum on the right of (5.7) vanishes and $0 \le 2(b - (\ell + 1)) \sum \|E_D([0, b]) v_{i_1 \dots i_\ell}\|_{\mathcal{H}}^2$. Since $b < m + 1 \le \ell + 1$, we get $E_D([0, b]) v(T) = 0$ for all $T \in \mathrm{STT}_\ell$. By density of the multiplets and letting $b \uparrow \alpha_m^z$, $E_D([0, \alpha_m^z)) \mathcal{H}_{z, \ell, \pi} = \{0\}$ for all $\ell \ge m$ and $\pi \in \{+, -\}$. Setting $m = \ell$ gives (5.8).

(3) Realize $\ell^\pi$ on the space $\mathcal{Y}_\ell$ of homogeneous harmonic polynomials of degree $\ell$ in $(x_1, x_2, x_3)$, with $(g \cdot p)(x) = p(g^{-1} x)$ when $\pi = (-1)^\ell$ and $(\det g) p(g^{-1} x)$ when $\pi = -(-1)^\ell$ (so the $\det$-twist flips the sign of all four reflections $\rho_1, \rho_2, \rho_3, \rho_{12}$). On $\{\rho_1 = \rho_2 = -1\}$, $P = \rho_1 \rho_2 \rho_3 = \rho_3$. Inspecting the standard bases: $\mathcal{Y}_0 = \mathbb{R} \cdot 1$ gives $(++++)$ for $0^+$ and $(----)$ for $0^-$; $\mathcal{Y}_1 = \mathrm{span}\{x_1, x_2, x_3\}$ has $(\rho_1, \rho_2)$-signs $(-+), (+-), (++)$ for $1^-$ (none equal to $(--)$) and $(+-), (-+), (--)$ for $1^+$, where $x_3$ has $\rho_3 = (-1)(-1) = +1$ and $\rho_{12} = (-1)(+1) = -1$, giving $(--+-)$; $\mathcal{Y}_2 = \mathrm{span}\{x_1 x_2, x_2 x_3, x_3 x_1, x_1^2 - x_2^2, 2 x_3^2 - x_1^2 - x_2^2\}$ has unique $(--)$ vector $x_1 x_2$ for $2^+$ (giving $(--++)$) and, after $\det$-twisting, $(--)$ vectors $x_1^2 - x_2^2$ (giving $(---+)$) and $2 x_3^2 - x_1^2 - x_2^2$ (giving $(----)$) for $2^-$. The two inclusions follow immediately. $\square$

### 5.3. Two-plane $H_4$ exclusion and companion $H_2/H_4$ bounds

**Theorem 5.3 (Conditional parity-odd scalar and axial-vector exclusion).**
*Assume Hypothesis (C). Then*

$$
\mathrm{spec}\bigl(D|_{\mathcal{H}_+^{--}}\bigr) \subset [3, \infty),
\qquad
\mathrm{spec}\bigl(D|_{\mathcal{H}_-^{--}}\bigr) \subset \bigl[\min(\Delta_\sigma + 2, 3), \infty\bigr).
\tag{5.10}
$$

*Consequently:*
1. *$E_D([0, 3)) \mathcal{H}_{+, 0, -} = E_D([0, 3)) \mathcal{H}_{+, 1, +} = \{0\}$. In particular, $\mathcal{H}_+$ contains no $\mathbb{Z}_2$-even parity-odd $SO(3)$-scalar ($0^-$) states (hence zero relevant $0^-$ conformal primaries with $0 < \Delta < 3$) and no $\mathbb{Z}_2$-even axial-vector ($1^+$) states with $\Delta < 3$.*
2. *$E_D([0, \min(\Delta_\sigma + 2, 3))) \mathcal{H}_{-, 0, -} = E_D([0, \min(\Delta_\sigma + 2, 3))) \mathcal{H}_{-, 1, +} = \{0\}$. In particular, every $\mathbb{Z}_2$-odd parity-odd $SO(3)$-scalar ($0^-$) or axial-vector ($1^+$) state in $\mathcal{H}_-$ has scaling dimension $\Delta \ge \min(\Delta_\sigma + 2, 3) \ge 5/2$.*

*Proof.* Write $(\gamma'_0, \gamma'_1, \gamma'_2, \gamma'_3) := (\mathrm{id}, \rho_2, \rho_1, \rho_1 \rho_2)$. For $n \ge 1$, $\tilde X = (\tilde x_1, \dots, \tilde x_n) \in \mathrm{Conf}_n(B_1 \cap Q_+)$, and $i = (i_1, \dots, i_n) \in \{0, 1, 2, 3\}^n$, define the continuum $u$-monomial vector

$$
|u_{\tilde X, i}\rangle := \sum_{a \in \{0, 1, 2, 3\}^n} \left(\prod_{r=1}^n (H_4)_{i_r, a_r + 1}\right) \bigl|(\gamma'_{a_1} \tilde x_1, \dots, \gamma'_{a_n} \tilde x_n)\bigr\rangle \in \mathcal{H}
\tag{5.11}
$$

Because the $\tilde x_r$ are pairwise distinct in the open quadrant $Q_+$, all $4n$ points in their $\langle \rho_1, \rho_2 \rangle$-orbits are pairwise distinct in $B_1^\times$, so every term of (5.11) is well-defined. Moreover, $|u_{\tilde X, i}\rangle$ has $(S, U_{\rho_1}, U_{\rho_2})$-charge $\chi(n_0, n_1, n_2, n_3)$, where $n_c$ counts the occurrences of $c$ in $i$.

For density, let $\mathrm{Conf}_n^{\mathrm{gen}}(B_1^\times)$ be the set of $X = (x_1, \dots, x_n) \in \mathrm{Conf}_n(B_1^\times)$ such that $x_{r, 1} \ne 0$, $x_{r, 2} \ne 0$ for all $r$, and $\tilde x_r := (|x_{r, 1}|, |x_{r, 2}|, x_{r, 3})$ are pairwise distinct. This is the complement of finitely many proper linear subspaces in $\mathrm{Conf}_n(B_1^\times)$, hence open and dense. By continuity of $X \mapsto |X\rangle$ (Proposition 5.1(1)), $\mathrm{span}(\{|\Omega\rangle\} \cup \{|X\rangle : n \ge 1,\, X \in \mathrm{Conf}_n^{\mathrm{gen}}(B_1^\times)\})$ is dense in $\mathcal{H}$. Inverting (1.2) via $H_4^T$ writes every such $|X\rangle$ as a linear combination of $4^n$ vectors $|u_{\tilde X, i}\rangle$. Applying the bounded orthogonal projector $P_{z, --} := \frac{1}{8}(I + z S)(I - U_{\rho_1})(I - U_{\rho_2})$ (which annihilates $|\Omega\rangle$) shows that the vectors $|u_{\tilde X, i}\rangle$ of charge $(q_0, 1, 1)$ (where $z = (-1)^{q_0}$) have dense linear span in $\mathcal{H}_z^{--}$.

For any two continuum $u$-monomials $|u_{\tilde X, i}\rangle$ and $|u_{\tilde Y, j}\rangle$ (with $\tilde X \in \mathrm{Conf}_n(B_1 \cap Q_+)$, $\tilde Y \in \mathrm{Conf}_m(B_1 \cap Q_+)$), note that $\iota$ commutes with $\rho_1, \rho_2$ and maps $B_1 \cap Q_+$ into $\{|w| > 1\} \cap Q_+$, and $|\gamma'_a \tilde y_\ell| = |\tilde y_\ell|$. Thus the $n + m$ points $\tilde x_1, \dots, \tilde x_n, \iota(\tilde y_1), \dots, \iota(\tilde y_m)$ are pairwise distinct in $Q_+$, so all $4(n + m)$ of their $\langle \rho_1, \rho_2 \rangle$-orbit points are pairwise distinct in $\mathbb{R}^3$. Rounding each $w$ among these $n + m$ points to $z^{(k)}(w) := (\lfloor r_k w_1 \rfloor, \lfloor r_k w_2 \rfloor, \lfloor r_k w_3 \rfloor)$ (which lies in $\mathbb{Z}_+^3$ with $z_1^{(k)}, z_2^{(k)} \ge 1$ for large $k$, and satisfies $\gamma'_a z^{(k)}(w) / r_k \to \gamma'_a w$), Theorem 3.1(3)(a) and (5.1) give

$$
\bigl\langle |u_{\tilde X, i}\rangle, |u_{\tilde Y, j}\rangle \bigr\rangle_{\mathcal{H}}
= \left(\prod_{\ell=1}^m |\tilde y_\ell|^{-2\Delta_\sigma}\right)
\lim_{k \to \infty} b_k^{n+m} \left\langle \prod_{r=1}^n u_{i_r}\bigl(z^{(k)}(\tilde x_r)\bigr) \prod_{\ell=1}^m u_{j_\ell}\bigl(z^{(k)}(\iota(\tilde y_\ell))\bigr) \right\rangle_{\beta_c}
\ge 0.
\tag{5.12}
$$

Now fix $z = (-1)^{q_0}$, a charge-$(q_0, 1, 1)$ monomial $u_A = |u_{\tilde X, i}\rangle$, and $t \in (0, 1]$. Put $G := \{\mathrm{id}, \rho_3, \rho_{12}, \rho_3 \rho_{12}\} \subset O(3)$ and $\bar u_A := \frac{1}{4} \sum_{g \in G} U_g u_A \in \mathcal{H}_z^{--++}$. By (3.7), each $U_g$ preserves $B_1 \cap Q_+$ and maps $u_A$ to a continuum $u$-monomial with coefficient $+1$, and $t^D U_h u_A = t^{n\Delta_\sigma} |u_{t h \tilde X, h \cdot i}\rangle$ is a positive multiple of a continuum $u$-monomial. Hence (5.12) gives $\langle U_g u_A, t^D U_h u_A \rangle_{\mathcal{H}} \ge 0$ for all $g, h \in G$ (all $8n$ orbit points are distinct since $|g \tilde x_r| < 1 < |\iota(t h \tilde x_\ell)|$). Because every $U_g$ is orthogonal and commutes with $t^D$, keeping the four diagonal terms $g = h$ yields

$$
\langle u_A, t^D u_A \rangle_{\mathcal{H}}
\le 4 \langle \bar u_A, t^D \bar u_A \rangle_{\mathcal{H}}
\qquad (t \in (0, 1]).
\tag{5.13}
$$

By Lemma 5.2(2)–(3), $\bar u_A \in \mathcal{H}_z^{--++} \subset \bigoplus_{\ell = 2}^\infty \mathcal{H}_{z, \ell, +}$, where $\mathrm{spec}(D) \subset [\alpha_z, \infty)$ with $\alpha_+ := 3$ and $\alpha_- := \min(\Delta_\sigma + 2, 3)$. Thus $\langle u_A, t^D u_A \rangle_{\mathcal{H}} \le 4 \|\bar u_A\|_{\mathcal{H}}^2 t^{\alpha_z} \le 4 \|u_A\|_{\mathcal{H}}^2 t^{\alpha_z}$. Applying the spectral-floor criterion proves (5.10).

For (1) and (2), $\mathcal{H}_{z, 0, -} \subset \mathcal{H}_z^{--}$ directly by Lemma 5.2(3). For $1^+$, every $w \in E_D([0, \alpha_z)) \mathcal{H}_{z, 1, +}$ decomposes into the three $(U_{\rho_1}, U_{\rho_2}, U_{\rho_3})$-eigenspaces $(+--), (-+-), (--+)$ (corresponding to $x_1, x_2, x_3$ in $\mathcal{Y}_1 \otimes \det$); the third lies in $\mathcal{H}_z^{--}$ and vanishes by (5.10), and $U_{\rho_{13}}, U_{\rho_{23}}$ map the first two into the third while preserving $E_D([0, \alpha_z)) \mathcal{H}_{z, 1, +}$, so $w = 0$. Finally, $\min(\Delta_\sigma + 2, 3) \ge 5/2$ by Proposition 5.1(3). (For $z = +$, this closes the gap $[E + 1, 3)$ left by [Xu26b, Lemma 3.2] and matches the $(\mathbb{Z}_2, P, \ell) = (+, -, 0)$ gap $\Delta \ge 3$ in [CDE+25, Table 6] on $\mathcal{H}_+$.) $\square$

**Theorem 5.4 (Companion one-plane and replica $H_2/H_4$ spectral bounds).**
*Assume Hypothesis (C), and put $\mathcal{H}_+^0 := \mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle$, $E := \inf \mathrm{spec}(D|_{\mathcal{H}_+^0})$, and $\mathcal{H}_z^{\rho_1 = -1} := \{u \in \mathcal{H}_z : U_{\rho_1} u = -u\}$.*
1. *$\mathrm{spec}(D|_{\mathcal{H}_-^{\rho_1 = -1}}) \subset \mathrm{spec}(D|_{\mathcal{H}_- \ominus \mathcal{H}_{-, 0, +}}) \subset [\min(\Delta_\sigma + 1, 2), \infty)$.*
2. *$\mathrm{spec}(D|_{\mathcal{H}_+^{\rho_1 = -1}}) \subset [\Delta_\sigma + \min(\Delta_\sigma + 1, 2), \infty)$, and hence $\mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathcal{H}_{+, 0, +}}) \subset [\Delta_\sigma + \min(\Delta_\sigma + 1, 2), \infty)$. In particular, if $\Delta_\sigma > 1/2$, then $E_D([0, 2])(\mathcal{H}_+ \ominus \mathcal{H}_{+, 0, +}) = \{0\}$ (no $\mathbb{Z}_2$-even $1^-$ state at $\Delta = 2$), and every $u \in \ker(D - 3) \cap \mathcal{H}_+^{--++}$ belongs to a conserved spin-$2$ parity-even primary multiplet: $u = \sqrt{2}\, u_{12}$ for an $SO(3)$-equivariant symmetric traceless multiplet $(u_{ij})_{1 \le i, j \le 3}$ in $\ker(D - 3) \cap \mathcal{H}_{+, 2, +}$ satisfying $u_{ij} \in \ker(P_k^*)$ and $u_{ij} \in \mathrm{dom}(K_k^*)$ (with $\|K_k^* u_{ij}\|_{\mathcal{H}} = \sqrt{6}\, \|u_{ij}\|_{\mathcal{H}}$) for all $i, j, k$, and $\sum_{j=1}^3 K_j^* u_{ji} = 0$ for all $i \in \{1, 2, 3\}$ (where $P_k, K_k$ have domain $\mathcal{D}_0$, so $K_k \subset P_k^*$ and $P_k \subset K_k^*$).*
3. *Let $v_0 := |\frac{1}{2} e_1, -\frac{1}{2} e_1\rangle - c_\sigma |\Omega\rangle \in \mathcal{H}_+^0$ and $\bar v_0 := \int_{O(3)} U_g v_0\, dg \in \mathcal{H}_{+, 0, +} \ominus \mathbb{R}|\Omega\rangle$ (normalized Haar measure). For all $t \in (0, 1]$,*

$$
\langle \bar v_0, t^D \bar v_0 \rangle_{\mathcal{H}} \ge c_\sigma^2 \Delta_\sigma 2^{-2\Delta_\sigma - 3} t^{2\Delta_\sigma + 1},
\tag{5.14}
$$

   *so $2\Delta_\sigma \le E \le \inf \mathrm{spec}(D|_{\mathcal{H}_{+, 0, +} \ominus \mathbb{R}|\Omega\rangle}) \le 2\Delta_\sigma + 1$. Moreover,*

$$
\mathrm{spec}\bigl(D|_{\mathcal{H}_- \ominus \mathbb{R}|\sigma\rangle}\bigr) \subset [E - \Delta_\sigma, \infty);
\tag{5.15}
$$

   *in particular, whenever $E > 2\Delta_\sigma$, we have $\ker(D - \Delta_\sigma) \cap \mathcal{H}_- = \mathbb{R}|\sigma\rangle$.*

*Proof.* (1) Since $U_{\rho_1} = I$ on $\mathcal{H}_{-, 0, +}$, we have $\mathcal{H}_-^{\rho_1 = -1} \subset \mathcal{H}_- \ominus \mathcal{H}_{-, 0, +} = \mathcal{H}_{-, 0, -} \oplus \bigoplus_{\ell = 1}^\infty \bigoplus_{\pi \in \{+, -\}} \mathcal{H}_{-, \ell, \pi}$. The bound follows immediately from Theorem 5.3(2) on $\mathcal{H}_{-, 0, -}$ and (5.8) on $\ell \ge 1$ (it also follows directly from one-plane $H_2$ folding, Lemma 2.3(1), averaged over $\{\mathrm{id}, \rho_2, \rho_3, \rho_2 \rho_3\}$).

(2) Work on $\mathcal{H} \otimes \mathcal{H}$ with the two-copy-plus-one-plane $H_4$ folding of Theorem 3.1(3)(c): $\gamma_1$ swaps the two replicas, $\gamma_2 := U_{\rho_1} \otimes U_{\rho_1}$, and $(s_{00}, s_{01}, s_{10}, s_{11}) = (\sigma_x, \sigma_{\rho_1 x}, \tilde\sigma_x, \tilde\sigma_{\rho_1 x})$. For $\tilde X \in \mathrm{Conf}_n(B_1 \cap H_+)$ and $i \in \{0, 1, 2, 3\}^n$, define the two-copy $u$-monomial $A = |u_{\tilde X, i}\rangle \in \mathcal{H} \otimes \mathcal{H}$ analogously to (5.11). Just as in (5.12), Theorem 3.1(3)(c), replica independence, and (5.1) give $\langle |u_{\tilde X, i}\rangle, |u_{\tilde Y, j}\rangle \rangle_{\mathcal{H} \otimes \mathcal{H}} \ge 0$ (since $|\tilde x_r| < 1 < |\iota(\tilde y_\ell)|$ and $\tilde x_{r, 1}, \tilde y_{\ell, 1} > 0$, all $2(n + m)$ points in the $\langle \rho_1 \rangle$-orbits are distinct). First-replica spin flip $S_1 := S \otimes I$ negates $(s_{00}, s_{01})$, so it acts on $(u_0, u_1, u_2, u_3)$ as $S_{12}$ in (5.5). Hence, if $A$ has $(S_{\mathrm{tot}}, \gamma_1, \gamma_2)$-charge $(0, 1, 1)$ (where $S_{\mathrm{tot}} := S \otimes S$), then $-S_1 A$ is a two-copy $u$-monomial with coefficient $+1$, so $\langle A, (t^D \otimes t^D) S_1 A \rangle \le 0$ for all $t \in (0, 1]$. Setting $A_\pm := \frac{1}{2}(I \pm S_1) A$, we obtain

$$
\langle A_+, (t^D \otimes t^D) A_+ \rangle
= \frac{1}{2}\langle A, (t^D \otimes t^D)(I + S_1) A \rangle
\le \frac{1}{2}\langle A, (t^D \otimes t^D)(I - S_1) A \rangle
= \langle A_-, (t^D \otimes t^D) A_- \rangle.
$$

Because $S_1$ commutes with $S_{\mathrm{tot}}$ and $\gamma_2$, we have $A_- \in (\mathcal{H}_-^{\rho_1 = +1} \otimes \mathcal{H}_-^{\rho_1 = -1}) \oplus (\mathcal{H}_-^{\rho_1 = -1} \otimes \mathcal{H}_-^{\rho_1 = +1})$. By Proposition 5.1(4) and part (1), $\|t^D \otimes t^D\| \le t^{\beta_0}$ on this subspace, where $\beta_0 := \Delta_\sigma + \min(\Delta_\sigma + 1, 2)$, so $\langle A_+, (t^D \otimes t^D) A_+ \rangle \le \|A\|^2 t^{\beta_0}$. For any even $n \ge 2$ and $X \in \mathrm{Conf}_n(B_1^\times)$ with $x_{r, 1} \ne 0$ and $(|x_{r, 1}|, x_{r, 2}, x_{r, 3})$ pairwise distinct (open and dense in $\mathrm{Conf}_n(B_1^\times)$), set $v := \frac{1}{2}(|X\rangle - |\rho_1 X\rangle) \in \mathcal{H}_+^{\rho_1 = -1}$ (note $v \perp |\Omega\rangle$). Then $v \otimes |\Omega\rangle - |\Omega\rangle \otimes v$ has $S_1 = +1$ and $(S_{\mathrm{tot}}, \gamma_1, \gamma_2)$-charge $(0, 1, 1)$, so inverting (1.2) via $H_4^T$ and projecting expresses it as a finite sum $\sum_r c_r A_+^{(r)}$. Hence $2 \langle v, t^D v \rangle_{\mathcal{H}} = \langle v \otimes |\Omega\rangle - |\Omega\rangle \otimes v, (t^D \otimes t^D)(v \otimes |\Omega\rangle - |\Omega\rangle \otimes v) \rangle \le C_X t^{\beta_0}$. Since such $v$ have dense linear span in $\mathcal{H}_+^{\rho_1 = -1}$, the spectral-floor criterion gives $\mathrm{spec}(D|_{\mathcal{H}_+^{\rho_1 = -1}}) \subset [\beta_0, \infty)$ (cf. [Hua26, Lemma 35.4]). Consequently $U_{\rho_1}$ acts as $I$ on the $O(3)$-invariant subspace $E_D([0, \beta_0)) \mathcal{H}_+$, hence so does every reflection $g \rho_1 g^{-1}$ ($g \in O(3)$); since reflections generate $O(3)$, $E_D([0, \beta_0)) \mathcal{H}_+ \subset \mathcal{H}_{+, 0, +}$, proving the second inclusion.

Now suppose $\Delta_\sigma > 1/2$, so $\beta_0 > 2$ and $E_D([0, 2])(\mathcal{H}_+ \ominus \mathcal{H}_{+, 0, +}) = \{0\}$. Let $u \in \ker(D - 3) \cap \mathcal{H}_+^{--++}$. By Lemma 5.2(3) and (5.8) (which gives $E_D([0, 4)) \mathcal{H}_{+, \ell, +} = \{0\}$ for $\ell \ge 3$), we have $u \in \ker(D - 3) \cap \mathcal{H}_{+, 2, +}$. Choose $T_0 := \frac{1}{\sqrt{2}}(e_1 \otimes e_2 + e_2 \otimes e_1) \in \mathrm{STT}_2$, and extend it to an orthonormal basis $\{T_0, \dots, T_4\}$ of $\mathrm{STT}_2$ corresponding to the five harmonic polynomials in Lemma 5.2(3); $T_0$ is the unique basis element with $(\rho_1, \rho_2, \rho_3, \rho_{12})$-signs $(--++)$. For each $a \in \{0, \dots, 4\}$, define $u_{T_a}(T) := 5 \int_{SO(3)} \langle T, g \cdot T_a \rangle U_g u\, dg \in \ker(D - 3) \cap \mathcal{H}_{+, 2, +}$ (which is $O(3)$-equivariant since $U_P u = u$ and $P = -I$ acts trivially on $\mathrm{STT}_2$), and put $u_{ij} := u_{T_0}(\Pi_2(e_i \otimes e_j))$. Projecting $u = Q_2 u = \sum_{a=0}^4 u_{T_a}(T_a)$ onto $\mathcal{H}_+^{--++}$ gives $u = u_{T_0}(T_0) = \sqrt{2}\, u_{12}$. Pick $w^{(n)} \in \mathcal{D}_0 \cap \mathcal{H}_+$ with $U_P w^{(n)} = w^{(n)}$ and $w^{(n)} \to u$, and form $v^{(n)}(T) := 5 \int_{SO(3)} \langle T, g \cdot T_0 \rangle U_g w^{(n)}\, dg \in \mathcal{D}_0 \cap \mathcal{H}_{+, 2, +}$, so $E_D(\{3\}) v_{ij}^{(n)} \to u_{ij}$. Because $K_k v_{ij}^{(n)} \in \bigoplus_{\ell'=1}^3 \mathcal{H}_{+, \ell', -}$, we have $E_D(\{2\}) K_k v_{ij}^{(n)} = 0$. For every $\xi \in \mathcal{D}_0$, (5.6) gives $\langle P_k \xi, E_D(\{3\}) v_{ij}^{(n)} \rangle_{\mathcal{H}} = \langle \xi, E_D(\{2\}) K_k v_{ij}^{(n)} \rangle_{\mathcal{H}} = 0$; letting $n \to \infty$ gives $u_{ij} \in \ker(P_k^*)$. Next, applying (5.9) with $I = \{3\}$ and $i = j = k$ (using $J_{kk} = 0$) to $v_{ab}^{(n)}$ (and to $v_{ab}^{(n)} - v_{ab}^{(m)}$) yields $\|E_D(\{4\}) P_k v_{ab}^{(n)}\|_{\mathcal{H}}^2 = 6 \|E_D(\{3\}) v_{ab}^{(n)}\|_{\mathcal{H}}^2$ and shows that $E_D(\{4\}) P_k v_{ab}^{(n)}$ converges in $\mathcal{H}$ to a vector $\eta_{k, ab}$ of norm $\sqrt{6}\, \|u_{ab}\|_{\mathcal{H}}$. By (5.6), $\langle K_k \xi, u_{ab} \rangle_{\mathcal{H}} = \lim_{n \to \infty} \langle \xi, E_D(\{4\}) P_k v_{ab}^{(n)} \rangle_{\mathcal{H}} = \langle \xi, \eta_{k, ab} \rangle_{\mathcal{H}}$ for all $\xi \in \mathcal{D}_0$, so $u_{ab} \in \mathrm{dom}(K_k^*)$ with $K_k^* u_{ab} = \eta_{k, ab}$. Finally, (5.7) at $\ell = 2$ and $I = \{3\}$ gives $\sum_i \|E_D(\{4\}) \sum_j P_j v_{ji}^{(n)}\|_{\mathcal{H}}^2 = 0$; letting $n \to \infty$ yields $\sum_{j=1}^3 K_j^* u_{ji} = 0$.

(3) Apply Lemma 2.3(1) to two independent replicas $\sigma^{(1)}, \sigma^{(2)}$ on $\{1, 2\} \times \Lambda_L$ with $\gamma$ swapping the replicas, $U(x) := \frac{1}{2}(\sigma^{(1)}(x) + \sigma^{(2)}(x))$, and $V(x) := \frac{1}{2}(\sigma^{(1)}(x) - \sigma^{(2)}(x))$. For any $X \in \mathrm{Conf}_{m+k}(B_1^\times)$, a continuum monomial $A \in \mathcal{H} \otimes \mathcal{H}$ of $m$ factors of $U$ and $k$ factors of $V$ at the points of $X$ satisfies $\langle A, B \rangle_{\mathcal{H} \otimes \mathcal{H}} \ge 0$ against any other such monomial $B$ (by Lemma 2.3(1), replica independence, and (5.1)). Since $S_1 = S \otimes I$ satisfies $S_1 U = -V$ and $S_1 V = -U$, when $m$ and $k$ are both odd we have $S_{\mathrm{tot}} A = A$, $\gamma A = -A$, and $S_1 A = (-1)^{m+k} A' = +A'$, where $A'$ swaps $U$ and $V$. Writing $A_\pm := \frac{1}{2}(I \pm S_1) A$, for every $g \in O(3)$ and $t \in (0, 1]$ we have both $\langle A, (t^D U_g)^{\otimes 2} A \rangle \ge 0$ and $\langle A, (t^D U_g)^{\otimes 2} S_1 A \rangle \ge 0$. Since $S_1$ commutes with $(t^D U_g)^{\otimes 2}$ and $A_+ \perp A_-$, these two quantities are $\langle A_+, (t^D U_g)^{\otimes 2} A_+ \rangle \pm \langle A_-, (t^D U_g)^{\otimes 2} A_- \rangle$, whence

$$
\bigl|\langle A_-, (t^D U_g)^{\otimes 2} A_- \rangle\bigr|
\le \langle A_+, (t^D U_g)^{\otimes 2} A_+ \rangle.
\tag{5.16}
$$

First take $x_\pm := \pm \frac{1}{2} e_1$ and $A := U(x_+) V(x_-)$ ($m = k = 1$). Since $\langle |\Omega\rangle, |x_+, x_-\rangle \rangle_{\mathcal{H}} = S_2(x_+, x_-) = c_\sigma$, we have $A_+ = \frac{1}{4}(v_0 \otimes |\Omega\rangle - |\Omega\rangle \otimes v_0)$ and $A_- = \frac{1}{4}(|x_-\rangle \otimes |x_+\rangle - |x_+\rangle \otimes |x_-\rangle)$. Multiplying (5.16) by $8$ gives (cf. [Dam26, `proof.md`, (VII)])

$$
\langle v_0, t^D U_g v_0 \rangle_{\mathcal{H}}
\ge \bigl|\langle |x_+\rangle, t^D |g x_+\rangle \rangle \langle |x_-\rangle, t^D |g x_-\rangle \rangle - \langle |x_+\rangle, t^D |g x_-\rangle \rangle \langle |x_-\rangle, t^D |g x_+\rangle \rangle\bigr|
= c_\sigma^2 t^{2\Delta_\sigma} \bigl|q_-^{-2\Delta_\sigma} - q_+^{-2\Delta_\sigma}\bigr|,
$$

where $\mu := e_1 \cdot g e_1$ and $q_\mp := 1 \mp \frac{t \mu}{2} + \frac{t^2}{16}$. For $\mu \in [\frac{1}{2}, 1]$ and $t \in (0, 1]$, we have $\frac{1}{2} < \frac{9}{16} \le (1 - t/4)^2 \le q_- < q_+ \le (1 + t/4)^2 \le \frac{25}{16} < 2$ and $q_+ - q_- = t \mu \ge t/2$. By the mean value theorem for $q \mapsto q^{-2\Delta_\sigma}$ on $[q_-, q_+]$, $q_-^{-2\Delta_\sigma} - q_+^{-2\Delta_\sigma} \ge 2\Delta_\sigma \cdot 2^{-2\Delta_\sigma - 1} (t/2) = \Delta_\sigma 2^{-2\Delta_\sigma - 1} t$. Since $g e_1$ is uniformly distributed on $S^2$, $\mu$ is uniform on $[-1, 1]$, so $\{g \in O(3) : \mu \ge \frac{1}{2}\}$ has Haar measure $\frac{1}{4}$. Integrating over $O(3)$ gives $\langle \bar v_0, t^D \bar v_0 \rangle_{\mathcal{H}} = \int_{O(3)} \langle v_0, t^D U_g v_0 \rangle_{\mathcal{H}}\, dg \ge c_\sigma^2 \Delta_\sigma 2^{-2\Delta_\sigma - 3} t^{2\Delta_\sigma + 1}$, proving (5.14). In particular $\bar v_0 \ne 0$, and comparing with $\langle \bar v_0, t^D \bar v_0 \rangle_{\mathcal{H}} \le \|\bar v_0\|_{\mathcal{H}}^2 t^{E_0}$ as $t \downarrow 0$ (where $E_0 := \inf \mathrm{spec}(D|_{\mathcal{H}_{+, 0, +} \ominus \mathbb{R}|\Omega\rangle})$), together with Proposition 5.1(4), yields $2\Delta_\sigma \le E \le E_0 \le 2\Delta_\sigma + 1$ (cf. [Goe26a, Proposition 3.1], [Xu26b, proof of Lemma 2.1], [Xu26a, Corollary 1.2], and [Dam26, `density.md`, (D8)]).

Next, for any monomial $A$ with $m, k$ both odd, since $\gamma S_1 = S_{\mathrm{tot}} S_1 \gamma = S_1 \gamma$ on $\{S_{\mathrm{tot}} = +1\}$, we have $\gamma A_+ = -A_+$, so $A_+ \in (\mathcal{H}_+ \otimes \mathcal{H}_+) \ominus \mathbb{R}(|\Omega\rangle \otimes |\Omega\rangle) = (\mathcal{H}_+^0 \otimes \mathbb{R}|\Omega\rangle) \oplus (\mathbb{R}|\Omega\rangle \otimes \mathcal{H}_+^0) \oplus (\mathcal{H}_+^0 \otimes \mathcal{H}_+^0)$. On this subspace $\|t^D \otimes t^D\| \le t^E$ for $t \in (0, 1]$, so (5.16) at $g = \mathrm{id}$ gives $\langle A_-, (t^D \otimes t^D) A_- \rangle \le \|A\|^2 t^E$. Let $\Lambda^2(\mathcal{H}_-) := \{\Psi \in \mathcal{H}_- \otimes \mathcal{H}_- : \gamma \Psi = -\Psi\}$, and let $D_2 := -\log(e^{-D} \otimes e^{-D}) \ge 0$ be the self-adjoint generator of the strongly continuous positive self-adjoint contraction semigroup $t^D \otimes t^D$ on $\mathcal{H} \otimes \mathcal{H}$. For odd $n_1, n_2 \ge 1$ and $(X, Y) \in \mathrm{Conf}_{n_1 + n_2}(B_1^\times)$ (open and dense in $\mathrm{Conf}_{n_1}(B_1^\times) \times \mathrm{Conf}_{n_2}(B_1^\times)$), the vector $w := |X\rangle \otimes |Y\rangle - |Y\rangle \otimes |X\rangle$ satisfies $S_{\mathrm{tot}} w = w$, $\gamma w = -w$, and $S_1 w = -w$. Expanding in $U, V$ (via $\sigma^{(1)} = U + V$, $\sigma^{(2)} = U - V$) and projecting onto $(S_{\mathrm{tot}} = +1, \gamma = -1, S_1 = -1)$ retains only $A_-$ terms with $m + k$ even and $k$ odd, i.e., $m, k$ both odd; thus $\langle w, (t^D \otimes t^D) w \rangle \le C_{X, Y} t^E$. Since such $w$ have dense linear span in $\Lambda^2(\mathcal{H}_-)$, the spectral-floor criterion yields $\mathrm{spec}(D_2|_{\Lambda^2(\mathcal{H}_-)}) \subset [E, \infty)$. Finally, for every $v \in \mathcal{H}_- \ominus \mathbb{R}|\sigma\rangle$, setting $\Psi := |\sigma\rangle \otimes v - v \otimes |\sigma\rangle \in \Lambda^2(\mathcal{H}_-)$ and using $v \perp |\sigma\rangle$ and $t^D |\sigma\rangle = t^{\Delta_\sigma} |\sigma\rangle$ gives

$$
2 c_\sigma t^{\Delta_\sigma} \langle v, t^D v \rangle_{\mathcal{H}}
= \langle \Psi, (t^D \otimes t^D) \Psi \rangle_{\mathcal{H} \otimes \mathcal{H}}
\le t^E \|\Psi\|_{\mathcal{H} \otimes \mathcal{H}}^2
= 2 c_\sigma \|v\|_{\mathcal{H}}^2 t^E.
$$

Dividing by $2 c_\sigma t^{\Delta_\sigma}$ gives $\langle v, t^D v \rangle_{\mathcal{H}} \le \|v\|_{\mathcal{H}}^2 t^{E - \Delta_\sigma}$ for all $t \in (0, 1]$, proving (5.15) (cf. [Hua26, Lemma 35.3]). $\square$

---

## 6. Strict Threshold Exclusion for $\mathbb{Z}_2$-Odd Parity-Odd Scalars

### 6.1. Hypothesis (M) and field automorphisms

To exclude a $\mathbb{Z}_2$-odd $0^-$ primary sitting precisely at the threshold $\Delta_\sigma + 2$ of Theorem 5.3, we add the following explicit continuum hypothesis on top of Hypothesis (C). (When $\Delta_\sigma < 3/4$, we have $2\Delta_\sigma < 3/2 < 3$, so all smeared moments below are absolutely integrable by Wick domination.)

For $f \in C_c^\infty(\mathbb{R}^3 \setminus \{0\})$, $s > 0$, and $g \in O(3)$, set $(\iota_* f)(y) := |y|^{2\Delta_\sigma - 6} f(\iota(y))$, $(d_{s, *} f)(y) := s^{\Delta_\sigma - 3} f(y/s)$, and $(g_* f)(y) := f(g^{-1} y)$.

**Hypothesis (M) (Random field, sphere-germ Markov property, and strict even gap).**
*In addition to Hypothesis (C), assume:*
- *(M1) (Random-field realization, uniform two-point bound, and $S_4$ smoothness.) We have $\Delta_\sigma < 3/4$, $S_4 \in C^\infty(\mathrm{Conf}_4(\mathbb{R}^3))$, and there exist $b \in (0, 3/2)$ and $C_0 < \infty$ such that along the sequence $(r_k, b_k)$ of Hypothesis (C),*

$$
b_k^2 G_{\beta_c}(z) \le C_0 \left(\frac{|z| + 1}{r_k}\right)^{-b}
\qquad (z \in \mathbb{Z}^3,\; k \ge 1).
\tag{6.1}
$$

   *(Note that setting $z = \lfloor r_k x \rfloor$ in (6.1), sending $k \to \infty$ via (C1)–(C2), and letting $|x| \to 0$ and $|x| \to \infty$ forces $b = 2\Delta_\sigma \in [1, 3/2)$, which is consistent and non-vacuous; the proof below uses (6.1) only on bounded rescaled balls.) Moreover, there is a probability space $(\Omega_0, \mathcal{F}, \mathbb{P})$ (with expectation $\mathbb{E}$) carrying a real-valued generalized random field $\{\Phi(f) : f \in C_c^\infty(\mathbb{R}^3)\}$, linear in $f$, with $\Phi(f) \in \bigcap_{1 \le p < \infty} L^p(\mathbb{P})$ and $\mathbb{E}[\prod_{j=1}^n \Phi(f_j)] = \int_{(\mathbb{R}^3)^n} S_n(x_1, \dots, x_n) \prod_{j=1}^n f_j(x_j)\, dx_1 \cdots dx_n$ for all $n \ge 1$. For each open $U \subset \mathbb{R}^3$, let $\mathcal{F}(U)$ be the $\mathbb{P}$-completed $\sigma$-algebra generated by $\{\Phi(f) : f \in C_c^\infty(U)\}$, and for $r > 0$ put $\mathcal{G}_r := \bigcap_{\delta \in (0, r)} \mathcal{F}(\{r - \delta < |x| < r + \delta\})$.*
- *(M2) (Sphere-germ Markov property, discrete spectrum, and ultracontractivity.) For every $r > 0$, $\mathcal{F}(B_r)$ and $\mathcal{F}(\mathbb{R}^3 \setminus \overline{B_r})$ are conditionally independent given $\mathcal{G}_r$. The inversion unitary $I$ on $L^2(\mathcal{F}(\mathbb{R}^3 \setminus \{0\}))$ (constructed from (M1) immediately below) satisfies $I Z = Z$ a.s. for every $Z \in L^2(\mathcal{G}_1)$. The operator $D$ on $\mathcal{H}$ has purely discrete spectrum (every point of $\mathrm{spec}(D)$ is an eigenvalue of finite multiplicity, with no finite accumulation point). Finally, for the isometric embedding $\Pi_1 : \mathcal{H} \to L^2(\mathcal{G}_1)$ defined below, for every $t > 0$ there exists $C_t < \infty$ such that $\|\Pi_1(e^{-t D} v)\|_{L^\infty(\mathbb{P})} \le C_t \|v\|_{\mathcal{H}}$ for all $v \in \mathcal{H}$.*
- *(M3) (Strict even gap.) $E := \inf \mathrm{spec}(D|_{\mathcal{H}_+ \ominus \mathbb{R}|\Omega\rangle}) > 2\Delta_\sigma$.*

Let us verify the preliminary constructions referenced in (M2) from (M1) and (C). For any $f \in C_c^\infty(\mathbb{R}^3)$, put $\sigma_f^2 := \iint |f(x)| |f(y)| S_2(x, y)\, dx\, dy < \infty$. By Wick domination, $\mathbb{E}[\Phi(f)^{2p}] \le \frac{(2p)!}{2^p p!} \sigma_f^{2p}$ for all $p \ge 0$. Since $\binom{2p}{p} \le 4^p$, we have $\frac{1}{p!}(\mathbb{E}[\Phi(f)^{2p}])^{1/2} \le (2^p / p!)^{1/2} \sigma_f^p$, so $\mathbb{E}[e^{\theta \Phi(f)}] < \infty$ for all $\theta \in \mathbb{R}$ and the Taylor series of $e^{i \theta \Phi(f)}$ converges in $L^2(\mathbb{P})$ for all $\theta \in \mathbb{R}$. Consequently: (i) for every finite tuple $(f_1, \dots, f_q)$, the law of $\mathbf{X} = (\Phi(f_1), \dots, \Phi(f_q))$ is uniquely determined by its moments (by Cramér–Wold and analyticity of the moment generating function); and (ii) for every open $U \subset \mathbb{R}^3$, polynomials in $\{\Phi(f) : f \in C_c^\infty(U)\}$ are dense in $L^2(\mathcal{F}(U))$ (if $Y \in L^2(\sigma(\mathbf{X}))$ is orthogonal to all polynomials, it is orthogonal to all $e^{i \xi \cdot \mathbf{X}}$, so $Y = 0$ a.s. by Fourier uniqueness; the union over finite tuples is dense in $L^2(\mathcal{F}(U))$).

By (5.2) and $S_{2p+1} = 0$, the substitutions $\Phi(f) \mapsto \Phi(\iota_* f)$, $\Phi(f) \mapsto \Phi(d_{s, *} f)$, $\Phi(f) \mapsto \Phi(g_* f)$ ($g \in O(3)$), and $\Phi(f) \mapsto -\Phi(f)$ preserve all joint moments on $C_c^\infty(\mathbb{R}^3 \setminus \{0\})$, hence extend uniquely from polynomials to orthogonal (unitary) operators $I$, $\mathcal{S}_s$, $\mathcal{U}_g$, and $\mathcal{S}_{\mathrm{flip}}$ on $L^2(\mathcal{F}(\mathbb{R}^3 \setminus \{0\}))$. For any such operator $\mathcal{T}$, because $\mathcal{T}$ preserves the joint law of every finite tuple $\mathbf{X}$, polynomial approximation yields $\mathcal{T}(H(Z_1, \dots, Z_m)) = H(\mathcal{T} Z_1, \dots, \mathcal{T} Z_m)$ a.s. first for polynomials $Z_j$ and then (passing to an a.s. convergent subsequence with dominated convergence) for all $Z_1, \dots, Z_m \in L^2(\mathcal{F}(\mathbb{R}^3 \setminus \{0\}))$ and every bounded continuous $H : \mathbb{R}^m \to \mathbb{R}$. Writing $\mathrm{clip}_K(t) := \max(-K, \min(K, t))$, applying this to $\mathrm{clip}_M$ shows $\|\mathcal{T} Z\|_{L^\infty} = \|Z\|_{L^\infty}$, and applying it to $\mathrm{clip}_M(x) \mathrm{clip}_K(y)$ as $K \to \infty$ gives $\mathcal{T}(X Y) = (\mathcal{T} X)(\mathcal{T} Y)$ a.s. for $X \in L^\infty$ and $Y \in L^2$. Moreover, $\mathcal{T}$ maps $L^2(\mathcal{F}(U))$ onto $L^2(\mathcal{F}(U'))$ for the corresponding image open set $U'$, so (by $\mathbb{P}$-completion) $I$ maps $L^2(\mathcal{G}_r)$ onto $L^2(\mathcal{G}_{1/r})$, $\mathcal{S}_s$ maps $L^2(\mathcal{G}_r)$ onto $L^2(\mathcal{G}_{s r})$, and both intertwine conditional expectations (as $L^2$-orthogonal projections). Also $\mathcal{S}_2 I = I \mathcal{S}_{1/2}$ (since $d_{2, *}(\iota_* f)(y) = 2^{\Delta_\sigma - 3} |y/2|^{2\Delta_\sigma - 6} f(2 y / |y|^2) = |y|^{2\Delta_\sigma - 6} 2^{3 - \Delta_\sigma} f(2 \iota(y)) = \iota_*(d_{1/2, *} f)(y)$).

Under the Markov and $I|_{\mathcal{G}_1} = \mathrm{id}$ clauses of (M2), for any $X, Y \in L^2(\mathcal{F}(B_1^\times))$,

$$
\mathbb{E}[X \cdot I Y]
= \mathbb{E}\bigl[\mathbb{E}[X \mid \mathcal{G}_1]\, \mathbb{E}[I Y \mid \mathcal{G}_1]\bigr]
= \mathbb{E}\bigl[\mathbb{E}[X \mid \mathcal{G}_1]\, I \mathbb{E}[Y \mid \mathcal{G}_1]\bigr]
= \mathbb{E}\bigl[\mathbb{E}[X \mid \mathcal{G}_1]\, \mathbb{E}[Y \mid \mathcal{G}_1]\bigr].
\tag{6.2}
$$

For monomials $X = \prod_{j=1}^n \Phi(f_j)$ and $Y = \prod_{\ell=1}^m \Phi(g_\ell)$ with $f_j, g_\ell \in C_c^\infty(B_1^\times)$, substituting $w_\ell = \iota(y_\ell)$ shows $\mathbb{E}[X \cdot I Y] = \langle |f_1 \otimes \dots \otimes f_n\rangle, |g_1 \otimes \dots \otimes g_m\rangle \rangle_{\mathcal{H}}$. By Proposition 5.1(1), $|f_1 \otimes \dots \otimes f_n\rangle \mapsto \mathbb{E}[X \mid \mathcal{G}_1]$ (and $|\Omega\rangle \mapsto 1$) extends uniquely to an isometry $\Pi_1 : \mathcal{H} \to L^2(\mathcal{G}_1)$. By polynomial density in $L^2(\mathcal{F}(B_1^\times))$, for every $Z \in L^2(\mathcal{F}(B_1^\times))$ we have $\mathbb{E}[Z \mid \mathcal{G}_1] \in \Pi_1(\mathcal{H})$; writing $[Z] := \Pi_1^{-1} \mathbb{E}[Z \mid \mathcal{G}_1] \in \mathcal{H}$, we have $\|[Z]\|_{\mathcal{H}} \le \|Z\|_{L^2}$, $\langle [X], [Y] \rangle_{\mathcal{H}} = \mathbb{E}[X \cdot I Y]$, $[\mathcal{S}_s Z] = s^D [Z]$ ($s \in (0, 1]$), $[\mathcal{U}_g Z] = U_g [Z]$ ($g \in O(3)$), and $[\mathcal{S}_{\mathrm{flip}} Z] = S [Z]$ (each verified on polynomials and extended by continuity).

### 6.2. Exclusion of $\Delta = \Delta_\sigma + 2$ in $\mathcal{H}_{-, 0, -}$

**Theorem 6.1 (Strict threshold exclusion for $\mathbb{Z}_2$-odd parity-odd scalars).**
*Assume Hypotheses (C) and (M). Then*

$$
\ker\bigl(D - (\Delta_\sigma + 2)\bigr) \cap \mathcal{H}_{-, 0, -} = \{0\},
\tag{6.3}
$$

*and consequently $\mathrm{spec}(D|_{\mathcal{H}_{-, 0, -}}) \subset (\Delta_\sigma + 2, \infty)$ (with $\inf \mathrm{spec}(D|_{\mathcal{H}_{-, 0, -}}) > \Delta_\sigma + 2$, taking $\inf \emptyset = +\infty$).*

*Proof.* Put $\lambda := \Delta_\sigma + 2 \in [\frac{5}{2}, \frac{11}{4})$ (since $\frac{1}{2} \le \Delta_\sigma < \frac{3}{4}$), $V := \ker(D - \lambda) \cap \mathcal{H}_-^{--}$ (finite-dimensional by (M2)), $G := \{\mathrm{id}, \rho_3, \rho_{12}, \rho_3 \rho_{12}\}$, $P_{++} := \frac{1}{4} \sum_{g \in G} U_g$, and $A(2) := \{x \in \mathbb{R}^3 : \frac{1}{2} < |x| < 2\}$. Note that once (6.3) is proved, the final assertion follows from Theorem 5.3(2) (as $\lambda < 3$) and discreteness of $\mathrm{spec}(D)$.

*Step 1: Identification of $P_{++} V = \mathbb{R} \psi_{12}$.* By (M3) and Theorem 5.4(3), $E_D(\{\Delta_\sigma\}) \mathcal{H}_- = \mathbb{R}|\sigma\rangle \subset \mathcal{H}_{-, 0, +}$. For any $F \in \widetilde{\mathcal{D}}_0$ (with $u := |F\rangle \in \mathcal{D}_0$) and sufficiently small $h \ne 0$, the finite-$\varepsilon$ adjointness in Lemma 5.2(1) gives $\langle |x + h e_i\rangle, u \rangle_{\mathcal{H}} = \langle |x\rangle, |U_{k_{h, i}} F\rangle \rangle_{\mathcal{H}}$ for $x \in B_1^\times$ near $0$ (with $x + h e_i \ne 0$). Letting $x \to 0$ gives $\langle |h e_i\rangle, u \rangle_{\mathcal{H}} = \langle |\sigma\rangle, |U_{k_{h, i}} F\rangle \rangle_{\mathcal{H}}$; differentiating at $h = 0$ yields $\langle \psi_i, u \rangle_{\mathcal{H}} = \langle |\sigma\rangle, K_i u \rangle_{\mathcal{H}}$. Similarly, differentiating $\langle |x_1 e_1 + x_2 e_2\rangle, u \rangle_{\mathcal{H}} = \langle |x_2 e_2\rangle, |U_{k_{x_1, 1}} F\rangle \rangle_{\mathcal{H}}$ in $x_2$ at $0$ and then in $x_1$ at $0$ yields $\langle \psi_{12}, u \rangle_{\mathcal{H}} = \langle \psi_2, K_1 u \rangle_{\mathcal{H}}$.

Fix a radial $f_0 \in C_c^\infty(B_1^\times)$ with $\int f_0(x)\, dx = 1$. Then $|f_0\rangle \in \mathcal{D}_0 \cap \mathcal{H}_{-, 0, +}$ and $\langle |\sigma\rangle, |f_0\rangle \rangle_{\mathcal{H}} = \int f_0(x) K(0, x)\, dx = c_\sigma = \||\sigma\rangle\|_{\mathcal{H}}^2$, so $E_D(\{\Delta_\sigma\}) |f_0\rangle = |\sigma\rangle$. Put $w_i := P_i |f_0\rangle \in \mathcal{D}_0 \cap \mathcal{H}_{-, 1, -}$ and $w_{ij} := (P_i P_j - \frac{1}{3}\delta_{ij} \sum_{k=1}^3 P_k^2) |f_0\rangle \in \mathcal{D}_0 \cap \mathcal{H}_{-, 2, +}$. By (5.6), for every $u \in \mathcal{D}_0$, $\langle u, E_D(\{\Delta_\sigma + 1\}) w_i \rangle_{\mathcal{H}} = \langle K_i u, |\sigma\rangle \rangle_{\mathcal{H}} = \langle u, \psi_i \rangle_{\mathcal{H}}$, so $E_D(\{\Delta_\sigma + 1\}) w_i = \psi_i$; likewise $\langle u, E_D(\{\lambda\}) w_{12} \rangle_{\mathcal{H}} = \langle K_1 u, E_D(\{\Delta_\sigma + 1\}) w_2 \rangle_{\mathcal{H}} = \langle K_1 u, \psi_2 \rangle_{\mathcal{H}} = \langle u, \psi_{12} \rangle_{\mathcal{H}}$, so $E_D(\{\lambda\}) w_{12} = \psi_{12}$.

For any $SO(3)$-equivariant multiplet $(v_j)_{j=1}^3$ in $\mathcal{D}_0 \cap \mathcal{H}_{-, 1, -}$, the $SO(3)$-invariant matrix $\langle |\sigma\rangle, K_i v_j \rangle_{\mathcal{H}}$ equals $\alpha \delta_{ij}$ for some $\alpha \in \mathbb{R}$. Since $\langle |\sigma\rangle, K_1 w_1 \rangle_{\mathcal{H}} = \langle \psi_1, w_1 \rangle_{\mathcal{H}} = \|\psi_1\|_{\mathcal{H}}^2 = 2\Delta_\sigma c_\sigma > 0$, setting $\tilde v_j := v_j - \frac{\alpha}{2\Delta_\sigma c_\sigma} w_j$ gives $E_D(\{\Delta_\sigma\}) K_i \tilde v_j = 0$ for all $i, j$. Applying (5.7) at $\ell = 1$ and $I = \{\Delta_\sigma + 1\}$ (using $\Delta_\sigma + 1 < 2$) gives $E_D(\{\Delta_\sigma + 1\}) \tilde v_j = 0$. By density of such multiplets, $E_D(\{\Delta_\sigma + 1\}) \mathcal{H}_{-, 1, -} = \mathrm{span}\{\psi_1, \psi_2, \psi_3\}$.

Next, by Lemma 5.2(3) and (5.8) (since $\Delta_\sigma + 3 > \lambda$), $P_{++} V \subset E_D(\{\lambda\}) \mathcal{H}_{-, 2, +}$. For any $SO(3)$-equivariant multiplet $(v_{jk})$ in $\mathcal{D}_0 \cap \mathcal{H}_{-, 2, +}$, we have $K_i v_{jk} \in \bigoplus_{\ell'=1}^3 \mathcal{H}_{-, \ell', -}$; since $E_D(\{\Delta_\sigma + 1\}) \mathcal{H}_{-, \ell', -} = \{0\}$ for $\ell' \ge 2$ by (5.8), $E_D(\{\Delta_\sigma + 1\}) K_i v_{jk} \in \mathrm{span}\{\psi_1, \psi_2, \psi_3\}$. The tensor $A_{a, i, j, k} := \langle \psi_a, K_i v_{jk} \rangle_{\mathcal{H}}$ is $SO(3)$-invariant and symmetric traceless in $(j, k)$; because $\mathrm{STT}_2$ occurs with multiplicity $1$ in $\mathbb{R}^3 \otimes \mathbb{R}^3$, Schur's lemma gives $A_{a, i, j, k} = \alpha (\delta_{aj} \delta_{ik} + \delta_{ak} \delta_{ij} - \frac{2}{3} \delta_{ai} \delta_{jk})$ with $\alpha = A_{1, 2, 1, 2}$. For $w_{jk}$, (5.6) gives $\langle \psi_1, K_2 w_{12} \rangle_{\mathcal{H}} = \langle E_D(\{\Delta_\sigma + 1\}) w_1, K_2 w_{12} \rangle_{\mathcal{H}} = \langle P_2 w_1, E_D(\{\lambda\}) w_{12} \rangle_{\mathcal{H}} = \|\psi_{12}\|_{\mathcal{H}}^2 = 4\Delta_\sigma(\Delta_\sigma + 1) c_\sigma > 0$ (as $P_2 P_1 = P_1 P_2$). Thus $\tilde v_{jk} := v_{jk} - \frac{\alpha}{\|\psi_{12}\|_{\mathcal{H}}^2} w_{jk}$ satisfies $E_D(\{\Delta_\sigma + 1\}) K_i \tilde v_{jk} = 0$, and (5.7) at $\ell = 2$, $I = \{\lambda\}$ (using $\lambda < 3$) forces $E_D(\{\lambda\}) \tilde v_{jk} = 0$. Hence $E_D(\{\lambda\}) \mathcal{H}_{-, 2, +} = \mathrm{span}\{E_D(\{\lambda\}) w_{jk}\}$, a single copy of $2^+$. By Lemma 5.2(3), $P_{++} V = \mathbb{R} \psi_{12}$ (one-dimensional).

*Step 2: Continuum mirror overlaps and $\tau$-filtered positivity.* Fix a nonnegative radial $\rho \in C_c^\infty(B_1)$ with $\int \rho = 1$, and put $\rho_\varepsilon(x) := \varepsilon^{-3} \rho(x/\varepsilon)$ and $\rho_{\varepsilon, x}(y) := \rho_\varepsilon(y - x)$. For $\psi \in C_c^\infty(H_+)$, set $R_1(\psi) := 0$ if $\psi \equiv 0$; otherwise let $d_0 := \mathrm{dist}(\mathrm{supp}\,\psi, \{x_1 = 0\}) > 0$. For $0 < \varepsilon < d_0 / 4$, define the $L^2(\mathbb{P})$-Bochner integral $R_1^{(\varepsilon)}(\psi) := \int_{H_+} \psi(x) \Phi(\rho_{\varepsilon, x}) \Phi(\rho_{\varepsilon, \rho_1 x})\, dx$ (continuous integrand since $\mathbb{E}[\Phi(g)^4] \le 3 \sigma_g^4$). For any $\delta \in (0, d_0)$ and $0 < \varepsilon, \varepsilon' < \delta / 4$, write $\mathbb{E}[R_1^{(\varepsilon)}(\psi) R_1^{(\varepsilon')}(\psi)] = \iint \psi(x) \psi(y) \int \rho_\varepsilon(u_1) \rho_\varepsilon(u_2) \rho_{\varepsilon'}(v_1) \rho_{\varepsilon'}(v_2) S_4(x + u_1, \rho_1 x + u_2, y + v_1, \rho_1 y + v_2)\, du\, dv\, dx\, dy$. By Wick domination and $ab \le \frac{1}{2}(a^2 + b^2)$, since opposite-half-space points are at distance at least $d_0$,

$$
S_4(x + u_1, \rho_1 x + u_2, y + v_1, \rho_1 y + v_2)
\le c_\sigma^2 \Bigl(2 d_0^{-4\Delta_\sigma} + \tfrac{1}{2}|x - y + u_1 - v_1|^{-4\Delta_\sigma} + \tfrac{1}{2}|\rho_1(x - y) + u_2 - v_2|^{-4\Delta_\sigma}\Bigr).
$$

Because $4\Delta_\sigma < 3$, on $\{|x - y| \le \delta\}$ integrating in $y$ first bounds the contribution by $C_\psi \delta^{3 - 4\Delta_\sigma}$ uniformly in $\varepsilon, \varepsilon' < \delta/4$; on $\{|x - y| > \delta\}$, all four arguments are separated by at least $\delta/2$, so uniform continuity of $S_4$ sends the inner integral uniformly to $S_4(x, \rho_1 x, y, \rho_1 y)$. Letting $\varepsilon, \varepsilon' \downarrow 0$ and then $\delta \downarrow 0$ gives $\mathbb{E}[R_1^{(\varepsilon)}(\psi) R_1^{(\varepsilon')}(\psi)] \to \iint \psi(x) \psi(y) S_4(x, \rho_1 x, y, \rho_1 y)\, dx\, dy < \infty$. Thus $R_1^{(\varepsilon)}(\psi)$ converges in $L^2(\mathbb{P})$ to a limit $R_1(\psi) \in L^2(\mathbb{P})$ (which lies in $L^2(\mathcal{F}(U))$ whenever $U$ is open, $\rho_1$-invariant, and contains $\mathrm{supp}\,\psi$). Moreover, for any $g, h \in C_c^\infty(\mathbb{R}^3)$ with $\mathrm{supp}\, g \cap \mathrm{supp}\, h = \emptyset$, the same Wick-domination $\delta$-split (using $2\Delta_\sigma < 3$) gives $\mathbb{E}[R_1(\psi) \Phi(g) \Phi(h)] = \lim_{\varepsilon \downarrow 0} \mathbb{E}[R_1^{(\varepsilon)}(\psi) \Phi(g) \Phi(h)] = \iiint \psi(x) g(w_1) h(w_2) S_4(x, \rho_1 x, w_1, w_2)\, dx\, dw_1\, dw_2$.

Check the symmetries of $R_1(\psi)$ (passing $\varepsilon \downarrow 0$ in $L^2(\mathbb{P})$): $\mathcal{S}_{\mathrm{flip}} R_1(\psi) = R_1(\psi)$, $\mathcal{U}_{\rho_1} R_1(\psi) = R_1(\psi)$, and $\mathcal{U}_g R_1(\psi) = R_1(\psi \circ g^{-1})$ for every $g \in O(3)$ fixing $e_1$ (in particular $\rho_2, \rho_3, \rho_{23}$). For $t > 0$, since $d_{t, *} \rho_{\varepsilon, x} = t^{\Delta_\sigma} \rho_{t\varepsilon, t x}$, substituting $y = t x$ gives $\mathcal{S}_t R_1(\psi) = R_1(d_{t, *}^{(2)} \psi)$ with $(d_{t, *}^{(2)} \psi)(y) := t^{2\Delta_\sigma - 3} \psi(y/t)$. For inversion, put $(\Theta_* \psi)(y) := |y|^{4\Delta_\sigma - 6} \psi(\iota(y)) \in C_c^\infty(H_+)$. Because $\iota$ is smooth and bi-Lipschitz near $\mathrm{supp}\,\psi$ and $\int (\iota_* \rho_{\varepsilon, x})(w)\, dw = \int |u|^{-2\Delta_\sigma} \rho_\varepsilon(u - x)\, du \to |x|^{-2\Delta_\sigma}$ uniformly, splitting $\mathbb{E}[(I R_1^{(\varepsilon)}(\psi)) R_1^{(\varepsilon)}(\Theta_* \psi)]$ at $|\iota(x) - y| \le \delta$ (integrating $y$ first on the near part, and substituting $x' = \iota(x)$ with $dx = |x'|^{-6} dx'$ on the far part) yields $\mathbb{E}[(I R_1(\psi)) R_1(\Theta_* \psi)] = \mathbb{E}[R_1(\Theta_* \psi)^2]$. By (5.2) with $g = \iota$, $\mathbb{E}[R_1(\Theta_* \psi)^2] = \mathbb{E}[R_1(\psi)^2] = \mathbb{E}[(I R_1(\psi))^2]$, so $I R_1(\psi) = R_1(\Theta_* \psi)$ a.s. Define $R_2(\psi) := \mathcal{U}_{\rho_{12}} R_1(\psi \circ \rho_{12})$ for $\psi \in C_c^\infty(\{x_2 > 0\})$, and for $\psi \in C_c^\infty(Q_+)$ put $\widetilde R_1(\psi) := R_1(\psi) + R_1(\psi \circ \rho_2)$ and $\widetilde R_2(\psi) := R_2(\psi) + R_2(\psi \circ \rho_1) = \mathcal{U}_{\rho_{12}} \widetilde R_1(\psi \circ \rho_{12})$. Both are invariant under $\mathcal{S}_{\mathrm{flip}}, \mathcal{U}_{\rho_1}, \mathcal{U}_{\rho_2}$, satisfy $I \widetilde R_j(\psi) = \widetilde R_j(\Theta_* \psi)$, $\mathcal{S}_t \widetilde R_j(\psi) = \widetilde R_j(d_{t, *}^{(2)} \psi)$, and $\mathcal{U}_{\rho_3} \widetilde R_j(\psi) = \widetilde R_j(\psi \circ \rho_3)$, and satisfy $\mathcal{U}_{\rho_{12}} \widetilde R_1(\psi) = \widetilde R_2(\psi \circ \rho_{12})$ (and hence $\mathcal{U}_{\rho_{12}} \widetilde R_2(\psi) = \widetilde R_1(\psi \circ \rho_{12})$).

Now pass $\tau$-filtered positivity from the lattice (cf. [Xu26b, Lemma 4.1 and Proposition 4.2] for the one-plane/two-copy analogue). Write $\mathbb{E}_k := \langle \cdot \rangle_{\beta_c}$, $\Phi_k(f) := r_k^{-3} b_k \sum_{z \in \mathbb{Z}^3} f(z/r_k) \sigma_z$, and for $\psi \in C_c^\infty(H_+)$ put $R_{1, k}(\psi) := r_k^{-3} b_k^2 \sum_{z \in \mathbb{Z}^3} \psi(z/r_k) \sigma_z \sigma_{\rho_1 z}$; for $\psi \in C_c^\infty(Q_+)$, put $\widetilde R_{1, k}(\psi) := r_k^{-3} b_k^2 \sum_{z \in \mathbb{Z}_+^3} \psi(z/r_k) R_1(z) = R_{1, k}(\psi + \psi \circ \rho_2)$, and similarly $\widetilde R_{2, k}(\psi) := r_k^{-3} b_k^2 \sum_{z \in \mathbb{Z}_+^3} \psi(z/r_k) R_2(z)$ (for all $k$, since $\psi$ vanishes outside $Q_+$, so every nonzero summand has $z_1, z_2 \ge 1$). For any $\alpha \in (0, 3)$, $z_0 \in \mathbb{Z}^3$, and $\delta > 0$, since $|u| \le |z - z_0| + \frac{\sqrt{3}}{2} < |z - z_0| + 1$ for $u \in (z - z_0) + [-\frac{1}{2}, \frac{1}{2}]^3$,

$$
r_k^{-3} \sum_{|z - z_0| \le \delta r_k} \left(\frac{|z - z_0| + 1}{r_k}\right)^{-\alpha}
\le r_k^{\alpha - 3} \int_{|u| \le \delta r_k + 1} |u|^{-\alpha}\, du
= \frac{4\pi}{3 - \alpha} (\delta + r_k^{-1})^{3 - \alpha}.
\tag{6.4}
$$

Using (6.1), Lemma 2.2(2), (6.4) with $\alpha = b < 3$ and $\alpha = 2b < 3$, and the local uniform convergence of (5.1) (splitting off the region where any two lattice points are within $\delta r_k$, letting $k \to \infty$, and then $\delta \downarrow 0$), we obtain:
- for all $g_1, \dots, g_p \in C_c^\infty(\mathbb{R}^3)$, $\mathbb{E}_k[\prod_{a=1}^p \Phi_k(g_a)] \to \mathbb{E}[\prod_{a=1}^p \Phi(g_a)]$ (in any Wick pairing $\pi$, if $|z_a - z_c| \le \delta r_k$, either $\{a, c\} \in \pi$, giving $O((\delta + r_k^{-1})^{3 - b})$ by (6.4), or summing their distinct partners first gives $O(1)$ and then summing $z_c$ gives $O((\delta + r_k^{-1})^3)$); hence by moment determinacy and Cramér–Wold, $(\Phi_k(g_1), \dots, \Phi_k(g_q)) \xrightarrow{d} (\Phi(g_1), \dots, \Phi(g_q))$;
- for all $\psi \in C_c^\infty(H_+)$, $\mathbb{E}_k[R_{1, k}(\psi)^2] \to \mathbb{E}[R_1(\psi)^2]$ (using $\alpha = 2b < 3$ on $\{|z - z'| \le \delta r_k\}$) and, for $g \in C_c^\infty(H_+)$, $h \in C_c^\infty(\rho_1 H_+)$, $\mathbb{E}_k[R_{1, k}(\psi) \Phi_k(g) \Phi_k(h)] \to \mathbb{E}[R_1(\psi) \Phi(g) \Phi(h)]$ (using $\alpha = b < 3$ on $\{|z - w_1| \le \delta r_k\} \cup \{|\rho_1 z - w_2| \le \delta r_k\}$).

For $\psi \in C_c^\infty(H_+)$ and $0 < \varepsilon < d_0/4$, let $R_1^{(\varepsilon, L)}(\psi) := \sum_{\ell=1}^L v_\ell \psi(x_\ell) \Phi(\rho_{\varepsilon, x_\ell}) \Phi(\rho_{\varepsilon, \rho_1 x_\ell})$ be a finite Riemann sum of $R_1^{(\varepsilon)}(\psi)$ (with mesh $\to 0$ as $L \to \infty$), and let $R_{1, k}^{(\varepsilon, L)}(\psi)$ be its $\Phi_k$-counterpart. Expanding the square, the preceding limits give $\lim_{k \to \infty} \mathbb{E}_k[(R_{1, k}(\psi) - R_{1, k}^{(\varepsilon, L)}(\psi))^2] = \|R_1(\psi) - R_1^{(\varepsilon, L)}(\psi)\|_{L^2}^2$, and by $\rho_{12}$-symmetry the same holds for $\widetilde R_{j, k}(\psi)$ ($j \in \{1, 2\}$, $\psi \in C_c^\infty(Q_+)$).

For nonnegative $f \in C_c^\infty(Q_+)$ and $i \in \{0, 1, 2, 3\}$, put $u_i(f) := \sum_{a=0}^3 (H_4)_{i, a+1} \Phi(f \circ \gamma'_a)$ and $u_{i, k}(f) := \sum_{a=0}^3 (H_4)_{i, a+1} \Phi_k(f \circ \gamma'_a) = r_k^{-3} b_k \sum_{z \in \mathbb{Z}_+^3} f(z/r_k) u_i(z)$. Given any $m, N \ge 0$, $\psi_1, \dots, \psi_m \in C_c^\infty(Q_+)$, $j_1, \dots, j_m \in \{1, 2\}$, a bounded nonnegative Lipschitz function $H : \mathbb{R}^m \to [0, \infty)$, nonnegative $f_1, \dots, f_N \in C_c^\infty(Q_+)$, and $i_1, \dots, i_N \in \{0, 1, 2, 3\}$, set $\mathbf{R} := (\widetilde R_{j_1}(\psi_1), \dots, \widetilde R_{j_m}(\psi_m))$, $W := \prod_{r=1}^N u_{i_r}(f_r)$, and similarly $\mathbf{R}_k, \mathbf{R}_k^{(\varepsilon, L)}, \mathbf{R}^{(\varepsilon, L)}, W_k$. By Theorem 3.1(3)(a), $\mathbb{E}_k[H(\mathbf{R}_k) W_k] \ge 0$ for every $k$. By convergence of $\mathbb{E}_k[W_k^2] \to \mathbb{E}[W^2]$, we have $M_W := \sup_k (\mathbb{E}_k[W_k^2])^{1/2} < \infty$. For fixed $\varepsilon, L$, continuous mapping gives $H(\mathbf{R}_k^{(\varepsilon, L)}) W_k \xrightarrow{d} H(\mathbf{R}^{(\varepsilon, L)}) W$, and boundedness of $H$ plus $M_W < \infty$ ensures uniform integrability, so $\mathbb{E}_k[H(\mathbf{R}_k^{(\varepsilon, L)}) W_k] \to \mathbb{E}[H(\mathbf{R}^{(\varepsilon, L)}) W]$. By Cauchy–Schwarz and Lipschitzness of $H$, $|\mathbb{E}_k[(H(\mathbf{R}_k) - H(\mathbf{R}_k^{(\varepsilon, L)})) W_k]| \le \mathrm{Lip}(H) M_W (\mathbb{E}_k[|\mathbf{R}_k - \mathbf{R}_k^{(\varepsilon, L)}|^2])^{1/2}$. Letting $k \to \infty$, then $L \to \infty$, and then $\varepsilon \downarrow 0$ yields

$$
\mathbb{E}\bigl[H(\mathbf{R}) W\bigr] \ge 0.
\tag{6.5}
$$

*Step 3: Filtered cone and extreme-ray scalarity.* For an open set $U \subset Q_+$, let $\mathcal{F}_+(U)$ be the class of random variables of the form $H(\widetilde R_{j_1}(\psi_1), \dots, \widetilde R_{j_m}(\psi_m))$ with $m \ge 0$, $j_a \in \{1, 2\}$, $\psi_a \in C_c^\infty(U)$, and $H : \mathbb{R}^m \to [0, \infty)$ bounded and Lipschitz (including $1$ for $m = 0$). Note that $\mathcal{F}_+(U)$ is closed under products, and every element is invariant under $\mathcal{S}_{\mathrm{flip}}, \mathcal{U}_{\rho_1}, \mathcal{U}_{\rho_2}$. Let $\mathcal{A}_+$ be the convex cone of finite nonnegative linear combinations of products $F \prod_{r=1}^N u_{i_r}(f_r)$ with $F \in \mathcal{F}_+(B_1 \cap Q_+)$, nonnegative $f_r \in C_c^\infty(B_1 \cap Q_+)$, and charge $\chi(n_0, n_1, n_2, n_3) = (1, 1, 1)$. Every $A \in \mathcal{A}_+$ lies in $L^2(\mathcal{F}(B_1^\times))$ with $[A] \in \mathcal{H}_-^{--}$. By Step 2 and (3.7), $\mathcal{A}_+$ is preserved by $\mathcal{S}_t$ ($t \in (0, 1]$) and by $\mathcal{U}_g$ ($g \in G$), and for $A, B \in \mathcal{A}_+$ and $t \in (0, 1]$, since $I(u_i(f)) = u_i(\iota_* f)$ with $\iota_* f \ge 0$ in $C_c^\infty(Q_+)$ and $I(\mathcal{F}_+(B_1 \cap Q_+)) \subset \mathcal{F}_+(Q_+)$, (6.5) gives $\langle [A], t^D [B] \rangle_{\mathcal{H}} = \mathbb{E}[A \cdot I(\mathcal{S}_t B)] \ge 0$. In particular, averaging over $G$ as in (5.13) gives $\langle [A], t^D [A] \rangle_{\mathcal{H}} \le 4 \langle P_{++} [A], t^D P_{++} [A] \rangle_{\mathcal{H}}$.

Let $P_V : \mathcal{H} \to V$ be the orthogonal projection, and put $\mathcal{C} := \overline{\{P_V [A] : A \in \mathcal{A}_+\}} \subset V$. Taking $F = 1$ and smooth approximate identities $f_r$ around the points of $\tilde X \in \mathrm{Conf}_N(B_1 \cap Q_+)$ approximates every charge-$(1, 1, 1)$ continuum $u$-monomial in $\mathcal{H}$, so $\mathrm{span}\{[A] : A \in \mathcal{A}_+\}$ is dense in $\mathcal{H}_-^{--}$ (as in Theorem 5.3); since $\dim V < \infty$, $\mathcal{C} - \mathcal{C} = V$. By Theorem 5.3 and (M2), $t^{-\lambda} t^D w \to P_V w$ in $\mathcal{H}$ as $t \downarrow 0$ for every $w \in \mathcal{H}_-^{--}$. Multiplying the two inequalities above by $t^{-\lambda}$, letting $t \downarrow 0$, and passing to the closure gives $\langle x, y \rangle_{\mathcal{H}} \ge 0$, $P_{++} x \in \mathcal{C}$, and $\|P_{++} x\|_{\mathcal{H}} \ge \frac{1}{2} \|x\|_{\mathcal{H}}$ for all $x, y \in \mathcal{C}$. Since $\psi_{12} \in V \setminus \{0\}$, pick $x_0 \in \mathcal{C} \setminus \{0\}$; then $e_0 := P_{++} x_0 / \|P_{++} x_0\|_{\mathcal{H}} \in \mathcal{C}$ is a unit vector spanning $P_{++} V = \mathbb{R} \psi_{12}$ (so $e_0 = \pm \psi_{12} / \|\psi_{12}\|_{\mathcal{H}}$). For every $x \in \mathcal{C}$, $\langle x, e_0 \rangle_{\mathcal{H}} = \|P_{++} x\|_{\mathcal{H}} \ge \frac{1}{2} \|x\|_{\mathcal{H}}$ (since $\langle x, e_0 \rangle_{\mathcal{H}} \ge 0$). Thus the base $\mathcal{B} := \{x \in \mathcal{C} : \langle x, e_0 \rangle_{\mathcal{H}} = 1\}$ is compact (contained in $\{\|x\|_{\mathcal{H}} \le 2\}$) and convex, and by Minkowski's theorem its extreme points span $\mathcal{C} - \mathcal{C} = V$.

Now adapt the extreme-ray argument of Goel [Goe26b, Lemma 2.4]. For any $f \in \mathcal{F}_+(A(2) \cap Q_+)$ satisfying $0 \le f \le 1$, $1 - f \in \mathcal{F}_+(A(2) \cap Q_+)$, and $\mathcal{U}_g f = f$ a.s. for all $g \in G$, define the linear operator $M(f) : V \to V$ by

$$
\langle M(f) x, y \rangle_{\mathcal{H}} := 4^\lambda \mathbb{E}\bigl[(\mathcal{S}_{1/2} \Pi_1 x)\, f \, I(\mathcal{S}_{1/2} \Pi_1 y)\bigr] \qquad (x, y \in V).
\tag{6.6}
$$

For $A \in \mathcal{A}_+$ and $t \in (0, 1)$, put $Z_t := \mathcal{S}_{1/2}((\mathcal{S}_{t/2} A) f) = (\mathcal{S}_{t/4} A)(\mathcal{S}_{1/2} f) \in \mathcal{A}_+$ (since $\mathcal{S}_{1/2} f \in \mathcal{F}_+(\{\frac{1}{4} < |x| < 1\} \cap Q_+)$). For every $y \in V$, using $I(\Pi_1 y) = \Pi_1 y$, unitarity of $\mathcal{S}_{1/2}$, and $\mathcal{S}_2 I = I \mathcal{S}_{1/2}$,

$$
\langle P_V [Z_t], y \rangle_{\mathcal{H}}
= \mathbb{E}[Z_t \cdot I(\Pi_1 y)]
= \mathbb{E}\bigl[(\mathcal{S}_{t/2} A)\, f \, I(\mathcal{S}_{1/2} \Pi_1 y)\bigr]
= \mathbb{E}\bigl[(\mathcal{S}_{1/2} \Pi_1(t^D [A]))\, f \, I(\mathcal{S}_{1/2} \Pi_1 y)\bigr],
$$

where the last equality conditions on $\mathcal{G}_{1/2}$ using (M2) (since $\mathcal{S}_{t/2} A \in L^2(\mathcal{F}(B_{1/2}))$, $f \cdot I(\mathcal{S}_{1/2} \Pi_1 y) \in L^2(\mathcal{F}(\{|x| > \frac{1}{2}\}))$ as $\mathcal{G}_2 \subset \mathcal{F}(\{\frac{3}{2} < |x| < \frac{5}{2}\})$, and $\mathbb{E}[\mathcal{S}_{t/2} A \mid \mathcal{G}_{1/2}] = \mathcal{S}_{1/2} \mathbb{E}[\mathcal{S}_t A \mid \mathcal{G}_1] = \mathcal{S}_{1/2} \Pi_1(t^D [A])$). Multiplying by $4^\lambda t^{-\lambda}$ and letting $t \downarrow 0$ (using $t^{-\lambda} t^D [A] \to P_V [A]$ in $\mathcal{H}$ and $\|f\|_{L^\infty} \le 1$) gives $4^\lambda t^{-\lambda} P_V [Z_t] \to M(f) P_V [A]$ in $V$. Hence $M(f) \mathcal{C} \subset \mathcal{C}$, and likewise $M(1 - f) \mathcal{C} \subset \mathcal{C}$. Also $M(1) = I_V$: for $f = 1$, $[Z_t] = (t/4)^D [A]$, so $4^\lambda t^{-\lambda} P_V [Z_t] = P_V [A]$. Thus $M(f) x + M(1 - f) x = x$. For any extreme point $x \in \mathcal{B}$, set $c_x := \langle M(f) x, e_0 \rangle_{\mathcal{H}} \in [0, 1]$: if $c_x = 0$ then $M(f) x = 0$; if $c_x = 1$ then $M(1 - f) x = 0$; if $c_x \in (0, 1)$ then $x = c_x (c_x^{-1} M(f) x) + (1 - c_x)((1 - c_x)^{-1} M(1 - f) x)$ in $\mathcal{B}$, forcing $M(f) x = c_x x$ in all cases. Because $f$ is $G$-invariant, $M(f)$ commutes with $U_g$ ($g \in G$) and hence with $P_{++}$. Since $P_{++} x = \langle x, e_0 \rangle_{\mathcal{H}} e_0 = e_0$ and $P_{++} V = \mathbb{R} e_0$, we have $c_x e_0 = P_{++} M(f) x = M(f) e_0 = P_{++} M(f) e_0 = \langle M(f) e_0, e_0 \rangle_{\mathcal{H}} e_0$, so $c_x = \langle M(f) e_0, e_0 \rangle_{\mathcal{H}}$. Since the extreme points of $\mathcal{B}$ span $V$, we conclude $M(f) = \langle M(f) e_0, e_0 \rangle_{\mathcal{H}} I_V$.

*Step 4: Symmetry comparison and reduction to $F(a, 1, 0) = F(a, 0, 1)$.* Suppose for contradiction that there exists a unit vector $u \in \ker(D - \lambda) \cap \mathcal{H}_{-, 0, -} \subset V$. By (M2), for every $v \in V$ we have $v = 2^\lambda e^{-(\log 2) D} v$, so $\Pi_1 v \in L^\infty(\mathbb{P})$, and thus $q_v(Z) := \mathbb{E}[(\mathcal{S}_{1/2} \Pi_1 v)\, Z \, I(\mathcal{S}_{1/2} \Pi_1 v)]$ is well-defined for all $Z \in L^1(\mathbb{P})$. Let $\varphi \in C_c^\infty(\{x_1, x_2, x_3 > 0\} \cap A(2))$ and put

$$
\Sigma(\varphi) := \sum_{g \in G} \mathcal{U}_g \widetilde R_1(\varphi)
= \widetilde R_1(\varphi) + \widetilde R_1(\varphi \circ \rho_3) + \widetilde R_2(\varphi \circ \rho_{12}) + \widetilde R_2(\varphi \circ \rho_3 \rho_{12}) \in L^2(\mathbb{P}).
$$

For each $L > 0$, $f_L := \frac{1}{2}(1 + \mathrm{clip}_L(\Sigma(\varphi))/L)$ satisfies the hypotheses of Step 3, so $\langle M(f_L) u, u \rangle_{\mathcal{H}} = \langle M(f_L) e_0, e_0 \rangle_{\mathcal{H}}$. Subtracting $\frac{1}{2}$, multiplying by $2 L \cdot 4^{-\lambda}$, and letting $L \to \infty$ by dominated convergence gives $q_u(\Sigma(\varphi)) = q_{e_0}(\Sigma(\varphi))$. For every $h \in O(3)$, $U_h u = (\det h) u$, so $q_u(\mathcal{U}_h Z) = (\det h)^2 q_u(Z) = q_u(Z)$ (using $\mathcal{U}_h(X Y) = (\mathcal{U}_h X)(\mathcal{U}_h Y)$ for $X \in L^\infty, Y \in L^2$ and $\mathcal{U}_h 1 = 1$). Hence $q_u(\Sigma(\varphi)) = 8 q_u(R_1(\varphi))$, and since $\rho_{23}$ fixes $e_1$ and preserves $\{x_1, x_2, x_3 > 0\} \cap A(2)$, $q_u(\Sigma(\varphi \circ \rho_{23})) = 8 q_u(\mathcal{U}_{\rho_{23}} R_1(\varphi)) = 8 q_u(R_1(\varphi)) = q_u(\Sigma(\varphi))$. Likewise, $U_g e_0 = e_0$ ($g \in G$) and $U_{\rho_2} e_0 = -e_0$ give $q_{e_0}(\Sigma(\varphi)) = 8 q_{e_0}(R_1(\varphi))$. Therefore $q_{\psi_{12}}(R_1(\varphi)) = q_{\psi_{12}}(R_1(\varphi \circ \rho_{23}))$.

To evaluate $q_{\psi_{12}}(R_1(\varphi))$, consider $H_0(z, w, x) := |w|^{-2\Delta_\sigma} S_4(z, x, \rho_1 x, \iota(w))$ for $z \in B_{1/8}$, $w \in B_{1/8}^\times$, and $x \in H_+ \cap A(2)$. Applying (5.2) with the inversion $g_*(p) := (p - 4 e_3) / |p - 4 e_3|^2$, we have $g_*(\iota(w)) = \frac{w - 4|w|^2 e_3}{1 - 8 w_3 + 16 |w|^2}$ and $|w|^{-2} \lambda_{g_*}(\iota(w)) = (1 - 8 w_3 + 16 |w|^2)^{-1}$, where $1 - 8 w_3 + 16 |w|^2 = |e_3 - 4 w|^2 \ge \frac{1}{4}$ on $B_{1/8}$, and the four points $z, x, \rho_1 x, \iota(w)$ (with $\iota(0) := \infty$) are pairwise distinct and avoid $4 e_3$. By $S_4 \in C^\infty(\mathrm{Conf}_4(\mathbb{R}^3))$, $H_0$ extends to a $C^\infty$ function on $B_{1/8} \times B_{1/8} \times (H_+ \cap A(2))$. Put $F(x) := \partial_{z_1} \partial_{z_2} \partial_{w_1} \partial_{w_2} H_0(0, 0, x) \in C^\infty(H_+ \cap A(2))$.

For integers $m \ge 12$, put $\eta_m(z) := m^3 \rho(m z - 2 e_3) \in C_c^\infty(B_{3/m}^\times) \subset C_c^\infty(B_{1/4}^\times)$ and $g_m := \partial_1 \partial_2 \eta_m$. Integrating by parts against $K(z, w)$ shows $|g_m\rangle \to \psi_{12}$ in $\mathcal{H}$ as $m \to \infty$. By (M2) ultracontractivity, $\|\Pi_1((1/2)^D |g_m\rangle) - 2^{-\lambda} \Pi_1 \psi_{12}\|_{L^\infty} \le C_{\log 2} \||g_m\rangle - \psi_{12}\|_{\mathcal{H}} \to 0$. Put $h_m := d_{1/4, *} g_m \in C_c^\infty(B_{1/16}^\times)$, so $\mathbb{E}[\Phi(h_m) \mid \mathcal{G}_{1/2}] = \mathcal{S}_{1/2} \Pi_1((1/2)^D |g_m\rangle)$ and $\mathbb{E}[I \Phi(h_m) \mid \mathcal{G}_2] = I \mathcal{S}_{1/2} \Pi_1((1/2)^D |g_m\rangle)$. Conditioning successively on $\mathcal{G}_{1/2}$ and $\mathcal{G}_2$ (first for $\mathrm{clip}_L(R_1(\varphi))$, then letting $L \to \infty$ by Hölder's inequality since $\Phi(h_m), \Phi(\iota_* h_m) \in L^4$ and $R_1(\varphi) \in L^2$) gives

$$
\mathbb{E}\bigl[\Phi(h_m)\, R_1(\varphi)\, \Phi(\iota_* h_m)\bigr]
= \mathbb{E}\bigl[(\mathcal{S}_{1/2} \Pi_1((1/2)^D |g_m\rangle))\, R_1(\varphi)\, I(\mathcal{S}_{1/2} \Pi_1((1/2)^D |g_m\rangle))\bigr]
\xrightarrow{m \to \infty} 4^{-\lambda} q_{\psi_{12}}(R_1(\varphi)).
$$

On the other hand, by Step 2 (as $\mathrm{supp}\, h_m \subset B_{1/16}^\times$ and $\mathrm{supp}\, \iota_* h_m \subset \{|p| > 16\}$), substituting $z' = z/4$ and $w' = \iota(w/4)$ and integrating by parts in $z_1, z_2, w_1, w_2$ gives

$$
\mathbb{E}\bigl[\Phi(h_m)\, R_1(\varphi)\, \Phi(\iota_* h_m)\bigr]
= 4^{-2\Delta_\sigma - 4} \int \varphi(x) \iint \eta_m(z) \eta_m(w)\, (\partial_{z_1} \partial_{z_2} \partial_{w_1} \partial_{w_2} H_0)(z/4, w/4, x)\, dz\, dw\, dx
\xrightarrow{m \to \infty} 4^{-2\lambda} \int \varphi(x) F(x)\, dx.
$$

Thus $q_{\psi_{12}}(R_1(\varphi)) = 4^{-\lambda} \int \varphi(x) F(x)\, dx$. Hence $\int \varphi(x)(F(x) - F(\rho_{23} x))\, dx = 0$ for all $\varphi \in C_c^\infty(\{x_1, x_2, x_3 > 0\} \cap A(2))$. By continuity of $F$ on $H_+ \cap A(2)$, $F(a, 1, \delta) = F(a, \delta, 1)$ for all $a, \delta \in (0, \frac{1}{8})$ (as $\sqrt{1 + a^2 + \delta^2} \in (1, 2)$); letting $\delta \downarrow 0$ yields $F(a, 1, 0) = F(a, 0, 1)$ for all $a \in (0, \frac{1}{8})$.

*Step 5: Short-distance expansion around $S_{1/2}(y)$ and contradiction.* Recall $v_0 = |\frac{1}{2} e_1, -\frac{1}{2} e_1\rangle - c_\sigma |\Omega\rangle \in \mathcal{H}_+^0$ from Theorem 5.4(3). Since $\bar v_0$ is an orthogonal projection of $v_0$ commuting with $t^D$, (5.14) gives $\langle v_0, t^D v_0 \rangle_{\mathcal{H}} \ge \langle \bar v_0, t^D \bar v_0 \rangle_{\mathcal{H}} \ge c_\sigma^2 \Delta_\sigma 2^{-2\Delta_\sigma - 3} t^{2\Delta_\sigma + 1}$. By (M2) and (M3), $E_\sigma := \min\{\mu > 0 : E_D(\{\mu\}) v_0 \ne 0\}$ exists and satisfies $2\Delta_\sigma < E \le E_\sigma \le 2\Delta_\sigma + 1 < \frac{5}{2} < 3$. Since $U_P v_0 = v_0$ (as $P$ swaps $\pm \frac{1}{2} e_1$), $E_D(\{E_\sigma\}) v_0$ has parity $+1$; since $E_\sigma < 3$, Theorem 5.3(1) excludes $1^+$ and (5.8) excludes $\ell \ge 2$, so $E_D(\{E_\sigma\}) v_0 \in \ker(D - E_\sigma) \cap \mathcal{H}_{+, 0, +}$. Let $\{v_1, \dots, v_d\}$ be an orthonormal basis of $\ker(D - E_\sigma) \cap \mathcal{H}_{+, 0, +}$ and put $C_{v_k} := \langle v_0, v_k \rangle_{\mathcal{H}}$, so $\sum_{k=1}^d C_{v_k}^2 = \|E_D(\{E_\sigma\}) v_0\|_{\mathcal{H}}^2 > 0$.

Each $v_k$ is a scalar primary: approximating $v_k$ by $\zeta_n \in \mathcal{D}_0 \cap \mathcal{H}_{+, 0, +}$, we have $K_i \zeta_n \in \mathcal{H}_{+, 1, -}$ and $E_\sigma - 1 < \frac{3}{2} < 2$, so $E_D(\{E_\sigma - 1\}) K_i \zeta_n = 0$ by (5.8), and (5.6) gives $\langle P_i \xi, v_k \rangle_{\mathcal{H}} = \lim_{n \to \infty} \langle \xi, E_D(\{E_\sigma - 1\}) K_i \zeta_n \rangle_{\mathcal{H}} = 0$ for all $\xi \in \mathcal{D}_0$. Hence the continuous function $h_k(x_1, x_2) := \langle |x_1, x_2\rangle, v_k \rangle_{\mathcal{H}}$ on $\mathrm{Conf}_2(B_1^\times)$ satisfies $(\partial_{x_{1, i}} + \partial_{x_{2, i}}) h_k = 0$ distributionally for $i = 1, 2, 3$. Writing $m = \frac{1}{2}(x_1 + x_2)$ and $r = x_1 - x_2$, for each fixed $r$ with $0 < |r| < 2$ the open set $U_r := \{m \in \mathbb{R}^3 : m \pm r/2 \in B_1^\times\}$ is a convex open set in $\mathbb{R}^3$ minus at most the two points $\pm r/2$, hence connected and containing $0$; testing against $(\partial_{m_i} \phi(m)) \rho_\delta(r' - r)$ and letting $\delta \downarrow 0$ shows $\nabla_m h_k(m + r/2, m - r/2) = 0$ distributionally on $U_r$, so $h_k(x_1, x_2) = h_k(r/2, -r/2)$. By $O(3)$-invariance of $v_k$, $h_k(r/2, -r/2) = h_k(\frac{|r|}{2} e_1, -\frac{|r|}{2} e_1)$, and from $s^{2\Delta_\sigma} h_k(\frac{s t}{2} e_1, -\frac{s t}{2} e_1) = \langle s^D |\frac{t}{2} e_1, -\frac{t}{2} e_1\rangle, v_k \rangle_{\mathcal{H}} = s^{E_\sigma} h_k(\frac{t}{2} e_1, -\frac{t}{2} e_1)$ ($s \in (0, 1]$, taking $(s, t) = (|r|, 1)$ if $|r| \le 1$ and $(|r|^{-1}, |r|)$ if $1 < |r| < 2$) we obtain $h_k(x_1, x_2) = C_{v_k} |x_1 - x_2|^{E_\sigma - 2\Delta_\sigma}$ on $\mathrm{Conf}_2(B_1^\times)$.

Now fix $y \in \{e_2, e_3\}$ and $a \in (0, \frac{1}{8})$, and apply (5.2) with $g_y(p) := 2(p - y)$ ($\lambda_{g_y} = 2$). For $z \in B_{1/8}$ and $w \in B_{1/8}^\times$, put $u_1 := 2(z - y)$ ($|u_1| \in (\frac{7}{4}, \frac{9}{4})$), $u_2 := 2(\iota(w) - y)$ ($|u_2| > 14$), $\xi_1 := \iota(u_1)$ ($|\xi_1| \in (\frac{4}{9}, \frac{4}{7})$), and $\xi_2 := \iota(u_2) = \frac{w - |w|^2 y}{2 |w - y|^2}$ ($|\xi_2| < \frac{1}{14}$), and define

$$
\Psi_y(z, w) := 2^{2\Delta_\sigma} |\xi_1|^{2\Delta_\sigma} |\xi_2|^{2\Delta_\sigma} |w|^{-2\Delta_\sigma} |\xi_1, \xi_2\rangle \in \mathcal{H}.
$$

Since $g_y(y \pm a e_1) = \pm 2 a e_1$ and $|2 a e_1, -2 a e_1\rangle = (4a)^{-2\Delta_\sigma} (c_\sigma |\Omega\rangle + (4a)^D v_0)$ (with $4a \in (0, \frac{1}{2})$), we have

$$
H_0(z, w, y + a e_1) = (2a)^{-2\Delta_\sigma} \bigl\langle c_\sigma |\Omega\rangle + (4a)^D v_0, \, \Psi_y(z, w) \bigr\rangle_{\mathcal{H}}.
\tag{6.7}
$$

Moreover, $|\xi_2| / |w| = (2 |w - y|)^{-1}$ is smooth and positive on $B_{1/8}$, and applying (5.2) with $g_0(p) := (p - e_1) / |p - e_1|^2$ to $S_4(\xi_1, \xi_2, u_1', u_2')$ (noting $g_0(u_2') = \frac{2 w' - |w'|^2(2y + e_1)}{4 - 4 w' \cdot (2y + e_1) + 5 |w'|^2}$ and $|w'|^{-2} \lambda_{g_0}(u_2') = (4 - 4 w' \cdot (2y + e_1) + 5 |w'|^2)^{-1}$, with denominator exceeding $2$ on $B_{1/8}$, and the four sets $\{|p| \le \frac{1}{14}\}$, $\{\frac{4}{9} \le |p| \le \frac{4}{7}\}$, $\{\frac{7}{4} \le |p| \le \frac{9}{4}\}$, $\{|p| \ge 14\} \cup \{\infty\}$ pairwise disjoint and avoiding $e_1$) shows via $S_4 \in C^\infty(\mathrm{Conf}_4(\mathbb{R}^3))$ that $\langle \Psi_y(z, w), \Psi_y(z', w') \rangle_{\mathcal{H}}$ extends to a $C^\infty$ function on $B_{1/8}^4$. By smooth kernel differentiation, $\Psi_y$ extends to a $C^\infty$ map $B_{1/8}^2 \to \mathcal{H}$, so $\Phi_y := \partial_{z_1} \partial_{z_2} \partial_{w_1} \partial_{w_2} \Psi_y(0, 0) \in \mathcal{H}$ exists, and differentiating (6.7) at $z = w = 0$ gives $F(y + a e_1) = (2a)^{-2\Delta_\sigma} \langle c_\sigma |\Omega\rangle + (4a)^D v_0, \Phi_y \rangle_{\mathcal{H}}$.

Using $|\xi_1 - \xi_2| = \frac{|z - \iota(w)|}{2 |z - y| |\iota(w) - y|}$, $|w| |\iota(w) - y| = |w - y|$ (as $|y| = 1$), and $|w| |z - \iota(w)| = (1 - 2 z \cdot w + |z|^2 |w|^2)^{1/2}$, we compute $\langle |\Omega\rangle, \Psi_y(z, w) \rangle_{\mathcal{H}} = c_\sigma (1 - 2 z \cdot w + |z|^2 |w|^2)^{-\Delta_\sigma}$ (independent of $y$) and

$$
\langle v_k, \Psi_y(z, w) \rangle_{\mathcal{H}}
= 2^{-E_\sigma} C_{v_k} |z - y|^{-E_\sigma} |w - y|^{-E_\sigma} \bigl(1 - 2 z \cdot w + |z|^2 |w|^2\bigr)^{-(\Delta_\sigma - E_\sigma / 2)}.
$$

For $y = (0, b_0, c_0)$ with $b_0^2 + c_0^2 = 1$, set $z = (z_1, z_2, 0)$, $w = (w_1, w_2, 0)$, and $\alpha := \Delta_\sigma - E_\sigma / 2$. Working modulo $(z_1^2, z_2^2, w_1^2, w_2^2)$, the three factors are $1 + E_\sigma b_0 z_2$, $1 + E_\sigma b_0 w_2$, and $1 + 2\alpha(z_1 w_1 + z_2 w_2) + 4\alpha(\alpha + 1) z_1 z_2 w_1 w_2$, whose $z_1 z_2 w_1 w_2$ coefficient is $4\alpha(\alpha + 1) + 2\alpha E_\sigma^2 b_0^2 = (2\Delta_\sigma - E_\sigma)(2\Delta_\sigma - E_\sigma + 2 + E_\sigma^2 b_0^2)$. Subtracting $y = e_3$ ($b_0 = 0$) from $y = e_2$ ($b_0 = 1$) gives $\langle v_k, \Phi_{e_2} - \Phi_{e_3} \rangle_{\mathcal{H}} = 2^{-E_\sigma} C_{v_k} E_\sigma^2 (2\Delta_\sigma - E_\sigma)$, while $\langle |\Omega\rangle, \Phi_{e_2} - \Phi_{e_3} \rangle_{\mathcal{H}} = 0$. By (M2), write $v_0 = \sum_{k=1}^d C_{v_k} v_k + v_{\mathrm{rem}}$ with $v_{\mathrm{rem}} \in E_D([E', \infty)) \mathcal{H}_+$ for some $E' > E_\sigma$ (the next eigenvalue of $D$ above $E_\sigma$, or $E_\sigma + 1$ if $v_{\mathrm{rem}} = 0$). Then $|\langle (4a)^D v_{\mathrm{rem}}, \Phi_{e_2} - \Phi_{e_3} \rangle_{\mathcal{H}}| \le (4a)^{E'} \|v_0\|_{\mathcal{H}} \|\Phi_{e_2} - \Phi_{e_3}\|_{\mathcal{H}}$, so as $a \downarrow 0$,

$$
F(a, 1, 0) - F(a, 0, 1)
= (2a)^{E_\sigma - 2\Delta_\sigma} \left(\sum_{k=1}^d C_{v_k}^2\right) E_\sigma^2 (2\Delta_\sigma - E_\sigma) + O\bigl(a^{E' - 2\Delta_\sigma}\bigr).
\tag{6.8}
$$

Since $\sum_{k=1}^d C_{v_k}^2 > 0$, $E_\sigma > 0$, and $2\Delta_\sigma - E_\sigma < 0$, the right-hand side of (6.8) is strictly negative for all sufficiently small $a \in (0, \frac{1}{8})$, contradicting $F(a, 1, 0) = F(a, 0, 1)$ from Step 4. $\square$

---

## 7. Obstructions and Sharpness

**Proposition 7.1 (Exact obstructions and sharpness of Theorem 4.3).**
1. *(Failure of three-plane signed Hadamard folding.) On a single free $\mathbb{Z}_2^3$-orbit of eight independent uniform spins $s \in \{-1, 1\}^{\mathbb{F}_2^3}$ ($\beta = 0$, expectation $\mathbb{E}_0$), let $w_a(s) := \sum_{p \in \mathbb{F}_2^3} (-1)^{a \cdot p} s_p$ ($a \in \mathbb{F}_2^3$) be the Walsh–Hadamard $\mathbb{Z}_2^3$-eigenbasis. For every choice of nonzero real scalars $(c_a)_{a \in \mathbb{F}_2^3}$ (in particular, all $256$ sign vectors $\epsilon \in \{-1, 1\}^{\mathbb{F}_2^3}$), at least one four-factor squarefree monomial in $\tilde w_a := c_a w_a$ has strictly negative expectation.*
2. *(Failure of naive $H_4$ Messager–Miracle-Sole monotonicity.) Let $\Gamma = \langle \rho_1, \rho_2 \rangle$. On the $8$-spin zero-field ferromagnet $V = \Gamma x \cup \Gamma y$ with $x = (1, 1, 1)$, $y = \rho_3(x) = (1, 1, -1)$, and four edges $\{g x, g y\}$ ($g \in \Gamma$) of coupling $\beta = \log 2$, we have $\langle u_1(x)^2 u_2(x)^2 \rangle = \frac{1}{2} < \frac{41}{50} = \langle u_1(x)^2 u_2(y)^2 \rangle$. On the $16$-spin disjoint union of two such pairs $(x_0, y_0) = ((1, 1, 1), (1, 1, -1))$ at coupling $\beta_0 = \log 4$ and $(x_1, y_1) = ((2, 1, 1), (2, 1, -1))$ at coupling $\beta_1 = \log 2$, the charge-$(1, 1, 1)$ monomials $A := u_3(x_0) u_1(x_1)^2$ and $B := u_3(x_0) u_2(x_1)^2$ (both supported in $\{x_3 > 0\}$) satisfy $\langle A (B - \rho_3 B) \rangle = -\frac{19}{85} < 0$.*
3. *(Sharpness of the exponent $5$ in Theorem 4.3.) There exists a delayed $T_{2g}$ reflection-positive kernel $(U_{\alpha, \alpha'})$ on $\mathbb{Z}^3$ and a constant $c_0 > 0$ such that for all $x \in \mathbb{Z}^3 \setminus \{0\}$ (with $r := |x|$),*

$$
U_{12, 12}(x) = \frac{c_0}{4\pi} \, \frac{3 r^4 - 15 r^2 (x_1^2 + x_2^2) + 105 x_1^2 x_2^2}{r^9}.
\tag{7.1}
$$

   *In particular, for every integer $R \ge 1$, $U_{12, 12}(R e_3) = \frac{3 c_0}{4\pi} R^{-5}$, $U_{12, 12}(R e_1) = -\frac{12 c_0}{4\pi} R^{-5}$, and $U_{12, 12}(R(e_1 \pm e_2)) = \frac{57 c_0}{16\pi} |R(e_1 \pm e_2)|^{-5}$, so the exponent $-5 + \varepsilon$ in (4.8) cannot be replaced by $-5 - \delta$ for any $\delta > 0$.*

*Proof.* (1) For any $p, q, r, t \in \mathbb{F}_2^3$, $\mathbb{E}_0[s_p s_q s_r s_t] = \delta_{pq}\delta_{rt} + \delta_{pr}\delta_{qt} + \delta_{pt}\delta_{qr} - 2 \delta_{pq}\delta_{qr}\delta_{rt}$. Hence, for any four distinct $a, b, c, d \in \mathbb{F}_2^3$ with $a \oplus b \oplus c \oplus d = 0$, the three pairing sums vanish (since $\sum_{p \in \mathbb{F}_2^3} (-1)^{e \cdot p} = 0$ for $e \ne 0$), leaving $\mathbb{E}_0[w_a w_b w_c w_d] = -2 \sum_{p \in \mathbb{F}_2^3} (-1)^{(a \oplus b \oplus c \oplus d) \cdot p} = -16$ (equivalently, $\sum_s w_a w_b w_c w_d = -4096$). Identifying $\mathbb{F}_2^3$ with $\{0, \dots, 7\}$ in binary, the three sets $A_1 := \{0, 1, 2, 3\}$, $A_2 := \{0, 1, 4, 5\}$, and $A_3 := \{2, 3, 4, 5\}$ each have XOR sum $0$ and satisfy $A_1 \triangle A_2 \triangle A_3 = \emptyset$. Therefore

$$
\prod_{j=1}^3 \mathbb{E}_0\!\left[\prod_{a \in A_j} \tilde w_a\right]
= (-16)^3 \prod_{a=0}^5 c_a^2
= -4096 \prod_{a=0}^5 c_a^2 < 0,
$$

so at least one of the three expectations is strictly negative.

(2) On a single pair $(x, y)$ at coupling $\beta \ge 0$, the four dimers $(\sigma_{g x}, \sigma_{g y})$ ($g \in \Gamma$) are independent with $\langle \sigma_{g x} \sigma_{g y} \rangle = t := \tanh \beta$. Thus $\langle R_a(x) \rangle = 0$, $\langle R_a(x) R_b(x) \rangle = 2 \delta_{ab}$, and $\langle R_a(x) R_b(y) \rangle = 2 t^2 \delta_{ab}$ for $a, b \in \{1, 2, 12\}$. By (3.3), $u_1^2 = 1 + \frac{1}{2}(-R_1 + R_2 - R_{12})$ and $u_2^2 = 1 + \frac{1}{2}(R_1 - R_2 - R_{12})$, so $\langle u_1(x)^2 u_2(x)^2 \rangle = 1 + \frac{1}{4}(-2 - 2 + 2) = \frac{1}{2}$ and $\langle u_1(x)^2 u_2(y)^2 \rangle = 1 - \frac{1}{2} t^2$. At $e^\beta = 2$, $t = \frac{3}{5}$, giving $1 - \frac{9}{50} = \frac{41}{50} > \frac{1}{2}$. Also $\langle u_3(x)^2 \rangle = 1$ and $\langle u_3(x) u_3(y) \rangle = t$. On the disjoint union with $e^{\beta_0} = 4$ ($t_0 = \frac{15}{17}$) and $e^{\beta_1} = 2$ ($t_1 = \frac{3}{5}$), independence gives $\langle A(B - \rho_3 B) \rangle = 1 \cdot \frac{1}{2} - \frac{15}{17} \cdot \frac{41}{50} = \frac{1}{2} - \frac{123}{170} = -\frac{19}{85} < 0$. (By continuity, the strict inequality persists after adding sufficiently small positive $\langle \rho_1, \rho_2, \rho_3 \rangle$-symmetric couplings making the graph connected.)

(3) Put $G_0(z) := (4\pi |z|)^{-1}$ on $\mathbb{R}^3 \setminus \{0\}$, pick a smooth radial function $\rho \in C_c^\infty(B_{1/4})$ with $\int_{\mathbb{R}^3} \rho(z)\, dz = 1$, and for $\alpha = ij \in \mathcal{I} = \{12, 23, 31\}$ set $F_\alpha := \partial_i \partial_j \rho \in C_c^\infty(B_{1/4})$ and $\widetilde U_{\alpha, \alpha'}(x) := \iint F_\alpha(u - x) F_{\alpha'}(w) G_0(u - w)\, du\, dw$ ($x \in \mathbb{Z}^3$). Since $G_0 \in L^1(B_1)$ and $|G_0| \le (4\pi)^{-1}$ on $\mathbb{R}^3 \setminus B_1$, we have $M_0 := \sup_{\alpha, \alpha', x} |\widetilde U_{\alpha, \alpha'}(x)| < \infty$. For $x \in \mathbb{Z}^3 \setminus \{0\}$, $|u - w| > \frac{1}{2}$ on $B_{1/4}(x) \times B_{1/4}(0)$; integrating by parts twice in $u$ and twice in $w$ and applying the mean-value property to the harmonic function $\partial_1^2 \partial_2^2 G_0$ on $\mathbb{R}^3 \setminus \{0\}$ gives $\widetilde U_{12, 12}(x) = (\partial_1^2 \partial_2^2 G_0)(x)$. Direct differentiation gives $\partial_1^2(r^{-1}) = -r^{-3} + 3 x_1^2 r^{-5}$ and $\partial_1^2 \partial_2^2(r^{-1}) = (3 r^4 - 15 r^2(x_1^2 + x_2^2) + 105 x_1^2 x_2^2) r^{-9}$, which at $e_3$, $e_1$, and $(e_1 \pm e_2)/\sqrt{2}$ equals $3$, $-12$, and $\frac{57}{4}$ respectively. In particular $M_0 \ge \frac{3}{\pi} > 0$; set $c_0 := M_0^{-1}$ and $U_{\alpha, \alpha'} := c_0 \widetilde U_{\alpha, \alpha'} : \mathbb{Z}^3 \to [-1, 1]$, giving (7.1).

For (T1), substituting $(u', w') = (w + x, u + x)$ gives $U_{\alpha, \alpha'}(-x) = U_{\alpha', \alpha}(x)$. Writing $\rho(z) = \rho_0(|z|)$ for $z \ne 0$, we have $F_\alpha(z) = q_\alpha(z) |z|^{-1} (r^{-1} \rho_0'(r))'|_{r = |z|}$, so $F_\alpha(g^{-1} z) = s(g, \alpha) F_{g \cdot \alpha}(z)$ for all $g \in O_h$ and all $z \in \mathbb{R}^3$ (at $z = 0$ by continuity); substituting $(u', w') = (g u, g w)$ gives (T1). For (T2), let $\psi \in C_c^\infty(H_+)$ be real and write $\widehat\psi_\perp(t, k) := \int_{\mathbb{R}^2} e^{-i k \cdot u_\perp} \psi(t, u_\perp)\, du_\perp$, so $\widehat\psi(p_1, k) = \int_0^\infty e^{-i p_1 t} \widehat\psi_\perp(t, k)\, dt \in \mathcal{S}(\mathbb{R}^3)$ and $\widehat{\psi \circ \rho_1}(p_1, k) = \widehat\psi(-p_1, k)$. Using $G_0(z) = \int_0^\infty (4\pi s)^{-3/2} e^{-|z|^2/(4s)}\, ds$, Plancherel, Fubini (since $|p|^{-2} \in L^1_{\mathrm{loc}}(\mathbb{R}^3)$ and $\widehat\psi \in \mathcal{S}(\mathbb{R}^3)$), and $\int_{\mathbb{R}} \frac{e^{-i p_1 (t + t')}}{p_1^2 + |k|^2}\, \frac{dp_1}{2\pi} = \frac{e^{-|k|(t + t')}}{2|k|}$ ($k \ne 0$, $t, t' > 0$), we get

$$
\iint_{\mathbb{R}^3 \times \mathbb{R}^3} \psi(u) \psi(\rho_1 w) G_0(u - w)\, du\, dw
= \int_{\mathbb{R}^3} \frac{\widehat\psi(p_1, k) \overline{\widehat\psi(-p_1, k)}}{p_1^2 + |k|^2}\, \frac{dp_1\, dk}{(2\pi)^3}
= \int_{\mathbb{R}^2} \left|\int_0^\infty e^{-|k| t} \widehat\psi_\perp(t, k)\, dt\right|^2 \frac{dk}{2|k|(2\pi)^2} \ge 0.
$$

By Euclidean invariance of $G_0$, the same holds for any affine reflection $\vartheta_{v, c}$ and any real $\psi \in C_c^\infty(\{z \cdot v > c\})$. Given $v \in \mathcal{N}$, $c \in \{0, -|v|^2/2\}$, and $(c_r, \alpha_r, x_r)$ with $x_r \cdot v \ge |v|^2$, set $\psi(u) := \sum_r c_r F_{\alpha_r}(u - x_r)$. Every $u \in \mathrm{supp}\,\psi$ satisfies $u \cdot v \ge |v|^2 - \frac{1}{4}|v| \ge \frac{3}{4} > 0 \ge c$, and $\psi(\vartheta_{v, c} w) = \sum_{r'} c_{r'} F_{\alpha_{r'}}(\vartheta_v(w - \vartheta_{v, c} x_{r'})) = \sum_{r'} c_{r'} s(\vartheta_v, \alpha_{r'}) F_{\vartheta_v \cdot \alpha_{r'}}(w - \vartheta_{v, c} x_{r'})$, so the inequality above reduces directly to (4.7). $\square$

**Remark 7.2 (Sharpness of Theorem 5.3 and barrier for parity-even scalars).**
1. The two thresholds in (5.10) are sharp for the full $\mathcal{H}_\pm^{--}$ sectors: writing $\mathcal{H}_{\pm, 2, +}^{--++} := \mathcal{H}_{\pm, 2, +} \cap \mathcal{H}_\pm^{--++}$, for $\Delta_\sigma \le 1$, $\psi_{12} \in \mathcal{H}_{-, 2, +}^{--++}$ saturates $\Delta = \Delta_\sigma + 2$ (Proposition 5.1(3)), and in any local 3D CFT containing a stress tensor (such as the 3D free massless scalar at $\Delta_\sigma = 1/2$), the component $T_{12} \in \mathcal{H}_{+, 2, +}^{--++}$ saturates $\Delta = 3$. In the critical 3D Ising model itself, the $\mathbb{Z}_2$-even observable $T_{12}^{\mathrm{lat}}$ is expected to decay as $R^{-6}$ (so improving Theorem 4.3 for $T_{12}^{\mathrm{lat}}$ must use more than delayed $T_{2g}$ reflection positivity, as Proposition 7.1(3) models $\partial_1 \partial_2 \phi$ of dimension $\frac{5}{2}$), and the lightest $\mathbb{Z}_2$-even $0^-$ primary is numerically estimated at $\Delta_{\mathrm{odd}} = 10.926226(11)$ [CDE+26].
2. The 3D generalized free field $\phi$ of dimension $\Delta_\sigma \in [\frac{1}{2}, \frac{3}{4})$ (including the local 3D free massless scalar at $\Delta_\sigma = \frac{1}{2}$), with centered Gaussian Schwinger functions of covariance $S_2(x, y) = |x - y|^{-2\Delta_\sigma}$, satisfies Möbius covariance, reflection positivity, Wick domination (with equality), and unfiltered $H_2$ and $H_4$ monomial positivity in the continuum analogues of all four geometries of Theorem 3.1(3): for two-plane folding on $Q_+$, the four fields $u_0, u_1, u_2, u_3$ are independent centered Gaussians with strictly positive covariances at distinct $x, y \in Q_+$ (for $u_3$, setting $g(s) := s^{-\Delta_\sigma}$, $s_0 := |x - y|^2$, $a := 4 x_1 y_1 > 0$, and $b := 4 x_2 y_2 > 0$, we have $\mathbb{E}[u_3(x) u_3(y)] = g(s_0) - g(s_0 + a) - g(s_0 + b) + g(s_0 + a + b) = \int_0^a \int_0^b g''(s_0 + u + v)\, du\, dv > 0$ by strict convexity of $g$), so every $u$-monomial has nonnegative expectation by Wick's theorem (and similarly for the replica foldings). Yet this theory has $E = 2\Delta_\sigma$ (from $:\!\phi^2\!:$) together with additional relevant **parity-even** scalar primaries $:\!\phi^3\!:$ at $\Delta = 3\Delta_\sigma < \frac{9}{4} < 3$ ($\mathbb{Z}_2$-odd; $\Delta = \frac{3}{2}$ at $\Delta_\sigma = \frac{1}{2}$) and $:\!\phi^4\!:$ at $\Delta = 4\Delta_\sigma < 3$ ($\mathbb{Z}_2$-even; $\Delta = 2$ at $\Delta_\sigma = \frac{1}{2}$). Thus proving $\Delta_{\sigma'} \ge 3$ and $\Delta_{\varepsilon'} \ge 3$ cannot follow from Möbius covariance, reflection positivity, Wick domination, and unfiltered $H_2/H_4$ positivity alone; it requires genuinely interacting input (for example, $E > 2\Delta_\sigma$ or stronger dynamical/locality input).

---

## 8. Exact Computational Verification

The standalone script `verify.py` (written from scratch for this submission, with no code copied or adapted from earlier Physics Commons submissions) checks the algebraic, combinatorial, and finite-box identities and explicit rational constants used in this paper. It uses only the Python 3.10+ standard library (the directive `from __future__ import annotations`, together with `collections`, `fractions`, `itertools`, and `sys`), with exact `int` and `fractions.Fraction` arithmetic, zero floating-point literals or calls, zero true-division operators, zero `assert` statements (all checks call an explicit `require` guard raising `RuntimeError`), and no network access or external data files. It does **not** certify the infinite-volume, functional-analytic, or complex-analytic steps (such as compactness, Stieltjes continuation, Peter–Weyl decomposition, or the continuum limits in Sections 4–6), which are proved in full in the text above.

Its seven sections (captured verbatim in `check_output.txt`) verify:
1. **$H_4$ algebra (Section 3.1, (1.2), (3.3), (3.7), (3.9)–(3.11), (5.5), Section 4.2):** orthogonality $H_4^T H_4 = H_4 H_4^T = I_4$, all $5$ orbit types $\tau_x$ and their overlap bijection, $1280$ interior and $1792$ stabilizer-restricted single-orbit monomials of degree at most $3$ per variable (covering all four nontrivial subgroups of $\Gamma$, including $\{1, \gamma_1 \gamma_2\}$), all $7$ canonical probes, $6$ signed-permutation symmetries ($\rho_1, \rho_2, \rho_{12}, S_{12}, S_{13}, S_{14}$) and the four-copy projector $P_G$, the $18$ mirror actions and support bounds on $T_{12}^{\mathrm{lat}}, T_{23}^{\mathrm{lat}}, T_{31}^{\mathrm{lat}}$, and the full $48$-element $O_h$ left-action identity $g T_\alpha^{\mathrm{lat}} = s(g, \alpha) T_{g \cdot \alpha}^{\mathrm{lat}}$ with $q_\alpha(g^{-1} x) = s(g, \alpha) q_{g \cdot \alpha}(x)$.
2. **Folding and high-temperature expansion (Theorem 3.1, Corollary 3.2):** exact folded Hamiltonian (3.4) for site-centered ($75$ spins, $54$ quotient edges), bond-centered ($48$ spins, $24$ crossing edges), two-copy-plus-one-plane, and four-copy geometries; $10240$ exact fixed-$\tau$ high-temperature checks of (3.5) on a $3 \times 3$ lattice; and $256$ exact factor-$2$ and factor-$8$ checks of (3.8) on an open-in-$z$ $2 \times 2 \times 4$ lattice (with bond-centered local $\rho_3$; the unreflected factor-$4$ inequality uses translation invariance and is proved analytically in Corollary 3.2).
3. **Four-color parity surgery (Theorem 3.3):** closed-form counts (including $4 M_s$), exact parity and activity of the surgery map $\Phi$ on $350$ deterministic test cases each for $Q_2^+$ ($|V| = 45$, $|V^\circ| = 20$, $|E| = 96$, $|\partial E| = 48$) and $Q_3^+$ ($|V| = 112$, $|V^\circ| = 63$, $|E| = 264$, $|\partial E| = 88$), and exhaustive checks over all sites of $Q_s^+$ and all admissible endpoint pairs on $E(Q_s^+) \cup \partial E(Q_s^+)$ of $\mu(\tau_x) \le \mu(\tau'_x)$, $\tau_{x, i} \le 2$, $\sum_{i=0}^3 J_{e, i}(\tau) \le 4\beta$, active $J_{e, i}(\tau') \ge \beta$, and the exact worst-case per-edge weight-ratio bound $\prod_{i=0}^3 \cosh J_{e, i}(\tau) / \bigl(\cosh J_{e, i}(\tau') (\tanh J_{e, i}(\tau'))^{\mathbf{1}_{J_{e, i}(\tau') > 0}}\bigr) \le (10/3)^4$ at $e^\beta = 2$ (bounding the aggregate $W/W'$ ratio via the product over the $M_s$ edges, rather than forming $W/W'$ separately on the sampled cases).
4. **Lattice constants (Lemma 2.3, Lemma 4.1, Theorem 4.2, Theorem 4.3):** the shift identity (4.2), the $u_3$ and $u_0 u_1$ second-difference identities, $C_1 = 180$ ($R \ge 32$), $C_2 = 291600$ ($R \ge 160$), the infrared constant $66/m$, $C_3 = 558122400$, the exact 1D torus $\mathbb{Z}/4\mathbb{Z}$ infrared-bound check at $e^{2\beta} = 3$ ($\widehat F(\pi) = 5/17 \le 9/20 < (\beta E(\pi))^{-1}$), the $24$ cone bases (unimodularity $|\det B| = 1$, every row of $B^{-1}$ having $\ell^1$-norm at most $2$, and $1/3 > 1/4$), the fourth-order discrete Leibniz rule, and the once-subtracted Stieltjes rescaling identity and the rational constants in (4.16) (plus $\sinh 2 > 3$ via $2 + 8/6 > 3$).
5. **CFT algebra (Proposition 5.1, Lemma 5.2, Theorem 6.1):** exact $O(3)$ branching of $\ell^\pm$ for $\ell = 0, \dots, 4$ into $\{\rho_1 = \rho_2 = -1\}$, $\mathfrak{so}(3, 2)$ commutators on all $20$ monomials of degree at most $3$ in $\mathbb{Q}[\Delta_\sigma, x_1, x_2, x_3]$ plus two-point kernel adjointness, the symmetric-traceless divergence eigenvalue $\ell + 1$ for $\ell = 1, \dots, 4$, the exact Taylor norms $12 \Delta_\sigma (2\Delta_\sigma - 1)$ and $4 \Delta_\sigma (\Delta_\sigma + 1)$, the Möbius involution $\varphi$ and Jacobian ratio $|y|^2$ (symbolic polynomial identities in $\mathbb{Q}[x_1, x_2, x_3]$ plus $4$ rational test points for $\varphi^2 = \mathrm{id}$, $\varphi \circ \rho_1 = \iota \circ \varphi$, and $\lambda_\varphi(\iota(y))/\lambda_\varphi(y) = |y|^2$), and the three-point anisotropy $E_\sigma^2 (2\Delta_\sigma - E_\sigma)$.
6. **Obstructions and sharpness (Proposition 7.1):** exhaustive check of all $256$ sign vectors for $H_8$ ($0/256$ valid; the three four-factor sums each equal $-4096$), exact $H_4$ MMS counterexamples ($1/2 < 41/50$ and $-19/85 < 0$), and $\partial_1^2 \partial_2^2 (r^{-1})$ with unit-vector values $3$, $-12$, and $57/4$.
7. **Fail-closed negative controls:** $6/6$ deliberately perturbed checks rejected with the expected `RuntimeError` (un-negated fourth row of $H_4$, wrong plane coupling, $s = 1$ surgery bridge, wrong target charge, halved infrared constant $1/(2\beta E(\pi))$ failing since $5/17 > 3/13$, and flipped $J_{ij}$ sign in $[K_i, P_j]$).

---

## References

*Premise status:* [ADCS15] is the sole external statistical-mechanics theorem invoked as a premise (all other classical inequalities and unitarity bounds are re-proved in full above). Every unrefereed preprint and earlier Physics Commons submission listed below is cited strictly for context, comparison, or attribution and is **never** used as a premise. The 13 classical articles marked *(metadata verified; full text not opened)* had their bibliographic records and Crossref update status verified (zero updates/errata as of 2026-12-26) and are cited solely for historical attribution of results re-proved here.

- **[ADCS15]** Michael Aizenman, Hugo Duminil-Copin, and Vladas Sidoravicius, *Random Currents and Continuity of Ising Model's Spontaneous Magnetization*, Commun. Math. Phys. **334** (2015), no. 2, 719–742. https://doi.org/10.1007/s00220-014-2093-y (`arXiv:1311.1937v3`). *(Published; sole external statistical-mechanics premise.)*
- **[Aiz82]** Michael Aizenman, *Geometric analysis of $\varphi^4$ fields and Ising models. Parts I and II*, Commun. Math. Phys. **86** (1982), no. 1, 1–48. https://doi.org/10.1007/BF01205659. *(Published; metadata verified; full text not opened.)*
- **[CDE+25]** Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Alexandre Homrich, Petr Kravchuk, Aike Liu, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Bootstrapping the 3d Ising stress tensor*, J. High Energy Phys. **2025** (2025), no. 3, 136. https://doi.org/10.1007/JHEP03(2025)136 (`arXiv:2411.15300v2`). *(Published; context only.)*
- **[CDE+26]** Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Petr Kravchuk, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Spectra and Correlators in the 3d Ising CFT*, `arXiv:2612.29505v1` (17 Dec 2026). https://arxiv.org/abs/2612.29505v1. *(Unrefereed preprint; not used as a premise.)*
- **[CLMX26a]** Chi-Ming Chang, Reiko Liu, Wen-Jie Ma, and Fengjun Xu, *From the 3D Lattice Ising Model to the Ising CFT. I. A Non-Gaussian Interacting Quantum Field Theory*, `hexagon:2612.02172v1` (posted 15 Dec 2026). https://hexagonmath.org/2612.02172v1. *(Unrefereed preprint; not used as a premise.)*
- **[CLMX26b]** Chi-Ming Chang, Reiko Liu, Wen-Jie Ma, and Fengjun Xu, *From the 3D Lattice Ising Model to the Ising CFT. II. A Unique Conformal Field Theory*, `hexagon:2612.03251v1` (posted 17 Dec 2026). https://hexagonmath.org/2612.03251v1. *(Unrefereed preprint; not used as a premise.)*
- **[Dam26]** Jacob Damböck, *A power bound in the axial energy normalization*, Physics Commons accepted submission #5985 (PC-90688, Grade B, 2026-12-24). https://github.com/JD-AI-Research-Labs/physics-commons-pc90688/tree/f4b58e2a997262d8b3e71a040c5e53e273aa93bf (opened `README.md`, `proof.md`, `density.md`). *(Not used as a premise; zero code reused.)*
- **[DCP25]** Hugo Duminil-Copin and Romain Panis, *New Lower Bounds for the (Near) Critical Ising and $\varphi^4$ Models' Two-Point Functions*, Commun. Math. Phys. **406** (2025), no. 3, Article 56. https://doi.org/10.1007/s00220-025-05236-2 (`arXiv:2404.05700v2`). *(Published; context only.)*
- **[EMN76]** Richard S. Ellis, James L. Monroe, and Charles M. Newman, *The GHS and other correlation inequalities for a class of even ferromagnets*, Commun. Math. Phys. **46** (1976), no. 2, 167–182. https://doi.org/10.1007/BF01608495. *(Published; metadata verified; full text not opened.)*
- **[Eva67]** N. T. Evans, *Discrete Series for the Universal Covering Group of the 3 + 2 de Sitter Group*, J. Math. Phys. **8** (1967), no. 2, 170–184. https://doi.org/10.1063/1.1705183. *(Published; metadata verified; full text not opened.)*
- **[FSS76]** J. Fröhlich, B. Simon, and T. Spencer, *Infrared bounds, phase transitions and continuous symmetry breaking*, Commun. Math. Phys. **50** (1976), no. 1, 79–95. https://doi.org/10.1007/BF01608557. *(Published; metadata verified; full text not opened.)*
- **[GHS70]** Robert B. Griffiths, C. A. Hurst, and S. Sherman, *Concavity of Magnetization of an Ising Ferromagnet in a Positive External Field*, J. Math. Phys. **11** (1970), no. 3, 790–795. https://doi.org/10.1063/1.1665211. *(Published; metadata verified; full text not opened.)*
- **[Gin70]** J. Ginibre, *General formulation of Griffiths' inequalities*, Commun. Math. Phys. **16** (1970), no. 4, 310–328. https://doi.org/10.1007/BF01646537. *(Published; metadata verified; full text not opened.)*
- **[Goe26a]** Dave Goel, *Thermal Critical Exponents and Hyperscaling Proved for 3D Ising Magnets*, `hexagon:2612.03280v1` (17 Dec 2026). https://hexagonmath.org/2612.03280v1. *(Unrefereed preprint; not used as a premise.)*
- **[Goe26b]** Dave Goel, *3D Ising Field Theory Proven Unique with a Mass Gap Above the Curie Point*, Zenodo v2 (v1 20 Dec 2026, v2 24 Dec 2026; `mathpreprints.org/TCMOX.STEPC`). https://doi.org/10.5281/zenodo.25582076. *(Unrefereed preprint; not used as a premise.)*
- **[Gri67]** Robert B. Griffiths, *Correlations in Ising Ferromagnets. I*, J. Math. Phys. **8** (1967), no. 3, 478–483. https://doi.org/10.1063/1.1705219. *(Published; metadata verified; full text not opened.)*
- **[Hua26]** Tzu Chen Huang, *Construction of the three-dimensional Ising conformal field theory*, `hexagon:2612.02399v2` (PDF dated 15 Dec 2026, posted 16 Dec 2026). https://hexagonmath.org/2612.02399v2. *(Unrefereed preprint; not used as a premise.)*
- **[KPSDV16]** Filip Kos, David Poland, David Simmons-Duffin, and Alessandro Vichi, *Precision islands in the Ising and O(N) models*, J. High Energy Phys. **2016** (2016), no. 8, 036. https://doi.org/10.1007/JHEP08(2016)036 (`arXiv:1603.04436v1`). *(Published; context only.)*
- **[KS68]** D. G. Kelly and S. Sherman, *General Griffiths' Inequalities on Correlations in Ising Ferromagnets*, J. Math. Phys. **9** (1968), no. 3, 466–484. https://doi.org/10.1063/1.1664600. *(Published; metadata verified; full text not opened.)*
- **[Leb74]** Joel L. Lebowitz, *GHS and other inequalities*, Commun. Math. Phys. **35** (1974), no. 2, 87–92. https://doi.org/10.1007/BF01646608. *(Published; metadata verified; full text not opened.)*
- **[Mac77]** G. Mack, *All unitary ray representations of the conformal group SU(2,2) with positive energy*, Commun. Math. Phys. **55** (1977), no. 1, 1–28. https://doi.org/10.1007/BF01613145. *(Published; metadata verified; full text not opened.)*
- **[Min98]** Shiraz Minwalla, *Restrictions imposed by superconformal invariance on quantum field theories*, Adv. Theor. Math. Phys. **2** (1998), no. 4, 783–851. https://doi.org/10.4310/ATMP.1998.v2.n4.a4 (`arXiv:hep-th/9712074v2`). *(Published; context/attribution; unitarity bounds re-proved in full.)*
- **[MMS77]** A. Messager and S. Miracle-Sole, *Correlation functions and boundary conditions in the Ising ferromagnet*, J. Stat. Phys. **17** (1977), no. 4, 245–262. https://doi.org/10.1007/BF01040105. *(Published; metadata verified; full text not opened.)*
- **[New75]** Charles M. Newman, *Gaussian correlation inequalities for ferromagnets*, Zeitschrift für Wahrscheinlichkeitstheorie und Verwandte Gebiete **33** (1975), no. 2, 75–93. https://doi.org/10.1007/BF00538350. *(Published; metadata verified; full text not opened.)*
- **[Per75]** J. K. Percus, *Correlation inequalities for Ising spin lattices*, Commun. Math. Phys. **40** (1975), no. 3, 283–308. https://doi.org/10.1007/BF01610004. *(Published; metadata verified; full text not opened.)*
- **[Qiu26]** Zhongpu Qiu, *Universal rotational invariance of two-point functions in cubic lattice models: Ising, Potts and O(N)*, `arXiv:2611.35889v1` (26 Nov 2026). https://arxiv.org/abs/2611.35889v1. *(Unrefereed preprint; not used as a premise.)*
- **[Xu26a]** Shuyang Xu, *Single-Correlator Bounds on the Lowest Even Scalar with Applications to the Three-Dimensional Ising Model*, Zenodo (23 Dec 2026). https://doi.org/10.5281/zenodo.25558825. *(Unrefereed preprint; not used as a premise.)*
- **[Xu26b]** Shuyang Xu, *Low Radial Levels and Angular Heat Traces of Critical Ising Fields*, Zenodo (revised 24 Dec 2026). https://doi.org/10.5281/zenodo.25586060. *(Unrefereed preprint; not used as a premise.)*
- **[YQ26]** Huai-Ming Yu (issue record; pinned `README.md` and `proof.md` list Huai-Ming Yu and Qingyun Qian), *Rank bounds for local observables at the critical point of the three-dimensional Ising model* (`README.md` title: *Critical 3D Ising · rank bounds for fixed local probes*), Physics Commons accepted submission #4763 (PC-10886, Grade C, 2026-12-22). https://github.com/hmyuuu/OP/blob/18e809cec5cfed64abb17436cf27f32c587268c9/problems/Ising3D-Track3B-bootstrap-rank/proof.md (opened `README.md`, `proof.md`). *(Not used as a premise; zero code reused.)*
