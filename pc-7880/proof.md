# Partial Results on the Dirac Spectral Gap Above the Two-Flavor QCD Chiral Transition (PC-7880)

**Problem:** PC-7880 (`PC-007880`), *Dirac spectral gap above the two-flavor QCD chiral transition* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-7880`).
**Claim:** `partial result` (the continuum question itself remains open).

---

## 1. Problem Statement, Scope Calibration, and Summary of Results

### 1.1. The open problem and conventions

PC-7880 considers continuum three-color ($SU(3)$) quantum chromodynamics with $N_f = 2$ degenerate dynamical quarks of mass $m > 0$ and zero baryon chemical potential, at a fixed temperature $T = 1/\beta_T$ above the restoration temperature $T_c$ of the massless theory's non-singlet chiral symmetry $SU(2)_L \times SU(2)_R$. For each thermal Euclidean gauge configuration, the eigenvalues of the massless Euclidean Dirac operator are written as $i\lambda$, and the density of its strictly positive eigenvalues per unit four-volume is averaged over the thermal gauge ensemble, giving a positive Borel measure $\mu_{V,m}$ on $(0,\infty)$. Exact topological zero modes ($\lambda = 0$) are excluded from the positive spectrum. Taking the thermodynamic limit $V \to \infty$ **before** sending $m \to 0^+$, the problem asks whether the lower edge of the support of the resulting positive spectral measure $\mu_0$,
$$
\lambda_g(T) := \inf \operatorname{supp}(\mu_0) \in [0,\infty],
$$
is strictly positive, where a gap requires $\mu_0((0,\lambda_g(T))) = 0$, whereas a density strongly suppressed near the origin can still carry strictly positive weight in every interval $(0,\varepsilon)$ and thus have $\lambda_g(T) = 0$. This question was posed in connection with effective $U(1)_A$ restoration and the Banks–Casher relation [34] by Cohen [24] (see also [1, 2]), restated as open in Glozman [17, Sec. 6.5, Eqs. (6.13)–(6.14) and text before Fig. 6.4], and studied analytically and numerically in [10, 11, 12, 14, 15, 18, 19, 20, 21, 22, 23, 25, 26, 27, 28, 29, 30, 31, 40].

Throughout this paper, we distinguish the inverse temperature $\beta_T = 1/T$ from the lattice gauge coupling $\beta_g$ (e.g., $\beta_g = 6/g^2$), and a target link $U_e^{(0)} \in SU(3)$ from the conjugate transpose $U_e^\dagger$. We write $\|A\|_{\mathrm{op}}$ for the spectral (operator) norm, $\|A\|_F$ or $\|A\|_{\mathrm{HS}} = (\operatorname{Tr}(A^\dagger A))^{1/2}$ for the Frobenius/Hilbert–Schmidt norm, and $B_\eta(U^{(0)}) := \{U \in SU(3) : \|U - U^{(0)}\|_{\mathrm{op}} \le \eta\}$. We take $4 \times 4$ Hermitian Euclidean Dirac matrices $\gamma_0, \gamma_1, \gamma_2, \gamma_3$ obeying $\{\gamma_\mu, \gamma_\nu\} = 2\delta_{\mu\nu} I_4$, and $\gamma_5 := \gamma_0 \gamma_1 \gamma_2 \gamma_3$, which satisfies $\gamma_5^\dagger = \gamma_5$, $\gamma_5^2 = I_4$, $\operatorname{Tr}\gamma_5 = 0$, and $\{\gamma_\mu, \gamma_5\} = 0$. All fermions satisfy antiperiodic boundary conditions in Euclidean time and periodic boundary conditions in space on finite tori; gauge fields are periodic in all four directions. Natural units $\hbar = c = k_B = 1$ are used.

To avoid assuming uniqueness of the thermodynamic or chiral limits, we work with vague convergence of Radon measures on $(0,\infty)$ (testing against $C_c((0,\infty))$). Because every $\varphi \in C_c((0,\infty))$ vanishes on a neighborhood of $0$, exact zero modes and any mass collapsing to $0$ never contribute to a vague limit $\mu_0$ on $(0,\infty)$.

### 1.2. Explicit scope calibration (what is and is not proved)

This submission **does not** resolve PC-7880 for continuum three-color two-flavor QCD. A rigorous nonperturbative construction of the four-dimensional continuum thermal QCD measure is itself open, and none of our lattice lower bounds is uniform as the lattice spacing $a \to 0$ at fixed physical $T = (a N_t)^{-1}$ and fixed physical $\varepsilon > 0$. Every result below belongs strictly to one of four explicitly delimited settings:

1. **Finite-spacing ($a > 0$) lattice QCD with unsmeared links (Sections 2–3).** For compact $SU(3)$ gauge links on $\Lambda = \mathbb{Z}_{N_t} \times \mathbb{Z}_L^3$ at fixed $a > 0$, fixed $N_t \ge 2$, and any measurable real-valued gauge action $S_g$ with finite single-link oscillation $C_g < \infty$ (including Wilson and plaquette-plus-rectangle improved actions at every finite $\beta_g$), we prove strictly positive lower bounds on $\mu_0([\lambda_1, \lambda_2])$ (hence $\lambda_g = 0$) in the exact order of limits $L \to \infty$ before $m \to 0^+$, excluding exact zero modes, for:
   - staggered fermions (even $N_t \ge 2$, even $L$, all determinant exponents $r \ge 0$, including rooted $N_f = 2$ at $r = 1/2$, with the standard caveat that the rooted fourth-root/square-root determinant is nonlocal at $a > 0$ and its continuum equivalence to two-flavor QCD is not proved) and naive fermions (all $N_t \ge 2$, all $r \ge 0$, carrying 16 doublers at $r = 1$) in Theorem 3.1;
   - unrooted, doubler-free, finite-even-$L_s$ four-dimensional effective domain-wall / polar-overlap fermions (negative Wilson mass $-M_0/a = -1/a$, scale parameter $\alpha > 0$, all $r \ge 0$, including $r = 2$ for $N_f = 2$, $am \in (0,1)$, measuring the positive spectrum of the Hermitian operator $H_{\mathrm{DW}}(0; U)$) in Theorem 3.4(a), giving $\lambda_g = 0$ for $\alpha = 1$ (Shamir and polar-Wilson) and $\lambda_g \le \mu_{\mathrm{res}}(\alpha, L_s)/a$ for $\alpha \ne 1$, with bounds **not** uniform as $L_s \to \infty$;
   - the exact Ginsparg–Wilson overlap **valence** operator (Wilson or Shamir/Möbius kernel, $M_0 = 1$) evaluated on any quenched, staggered, naive, or finite-even-$L_s$ domain-wall sea in Theorem 3.4(b) (a mixed-action / partially quenched setting, not a dynamical exact-overlap sea).
   All of these bounds apply to **unsmeared** links (not stout-smeared links, as used in [15], nor low-mode-reweighted ensembles) and decay like $\exp(-O((a^4 T \varepsilon^3)^{-1} \ln(1/(a\varepsilon))))$ as $a \to 0$ at fixed physical $T$ and $\varepsilon$. They therefore do not exclude a gap opening in the continuum limit $a \to 0$.

2. **Conditional finite-spacing ($a > 0$) exact $N_f = 2$ Neuberger overlap QCD under Lüscher admissibility (Section 4).** For exact ($L_s = \infty$) Neuberger overlap sea and valence quarks ($N_f = 2$, $M_0 = 1$, unsmeared links) restricted to the Lüscher-admissible set $\mathcal{A}_{\epsilon_1} = \{\max_p \|I_3 - U_p\|_{\mathrm{op}} \le \epsilon_1\}$ with $\epsilon_1 \in (0, 1/40]$ and a continuous, gauge-invariant, spatially translation-invariant gauge action $S_g$ on $SU(3)^E$ with single-link oscillation $\le C_g$, Theorem 4.3(a) is an **explicitly conditional statement**: it requires both (H1) a uniform upper bound $C_\pi$ on the averaged overlap resolvent trace (controlled by the bare pion susceptibility $\chi_\pi^{\mathrm{GW}}$) and (H2) a strictly positive limiting probability $p_0 > 0$ of finding a locally smooth box of radius $2R$ with plaquette defect $\le \epsilon_0 = \epsilon_1 / (100 R N_t)$. Neither (H1) nor fixed-$\beta_g$ (H2) is proved here. For the Wilson gauge action on $\mathcal{A}_{\epsilon_1}$, Theorem 4.3(b) proves (H2) with $p_0 \ge 1/2$ for all $\beta_g \ge \beta_0(\varepsilon, N_t, \epsilon_1)$, yielding, conditionally on (H1) at that $\beta_g$, $a\lambda_g \le C(\epsilon_1, N_t) (\ln \beta_g / \beta_g)^{1/5} \to 0$ as $\beta_g \to \infty$ at fixed $N_t$. Because asymptotic freedom gives only $\beta_g \sim \ln(1/a)$ while $N_t = (aT)^{-1}$ grows like $1/a$, this weak-coupling bound does not reach the continuum limit at fixed physical $T$ and $\varepsilon$.

3. **Deterministic continuum PDE bounds and one-loop perturbative potential (Section 5).** Theorem 5.1 is a deterministic spectral theorem for the four-dimensional continuum thermal Dirac operator on $S^1_{\beta_T} \times \mathbb{R}^3$ (and local $L^\infty$ stability on $S^1_{\beta_T} \times \mathbb{T}^3_L$ for $L > 2R$) in smooth, compactly supported, static, purely temporal, topologically trivial ($Q = 0$) $SU(3)$ Polyakov-loop-island backgrounds; it does **not** prove positive probability of such islands under the interacting continuum QCD path integral. Proposition 5.2 evaluates the exact constrained extrema of the **one-loop perturbative**, constant-$A_0$, massless ($m = 0$) Gross–Pisarski–Yaffe/Weiss effective potential for $N_c = 3, N_f = 2$ on $\{P \in SU(3) : -1 \in \sigma(P)\}$; it omits $O(g^2 T^4)$ higher-loop, gradient, and nonperturbative corrections, and the resulting $\exp(-\frac{13\pi^6}{24}(T/\varepsilon)^3)$ Lifshitz-tail estimate in Remark 5.3 is explicitly heuristic (not a theorem for QCD).

4. **Truncated interacting $N_f = 2$ caloron–anticaloron zero-mode-zone (ZMZ) model (Section 6) and conditional spectral consequences (Section 7).** Theorem 6.2 proves $\lambda_g = 0$, $O(m)$ chiral condensate, exponential void-probability lower bounds, and strictly positive total $\chi_\pi^{\mathrm{ZMZ}} - \chi_\delta^{\mathrm{ZMZ}}$ (including the exact zero-mode term) in a **phenomenological, truncated** three-dimensional grand-canonical hard-core ZMZ ensemble (hard-core diameter $r_0 > 0$, small fugacity $0 < z < 1/K_1$, exponentially decaying overlap with arbitrary power-law prefactor $\gamma \ge 0$), extending the numerical model of Kovács [19]. It omits non-zero-mode (bulk) Dirac modes, classical gauge-field interactions outside the hard core, caloron-size fluctuations, and higher-order semiclassical corrections; it is not a derivation of the continuum QCD functional integral. Theorem 7.1, Proposition 7.2, and Corollary 7.3 establish exact Ginsparg–Wilson and abstract-measure conditional relations connecting gaps, $U(1)_A$ susceptibilities, topological susceptibility $\chi_t$, and analyticity of the subtracted Stieltjes transform $g_3(z)$ and Cohen's valence condensate.

None of the unrefereed preprints or conference proceedings [24, 25, 26, 27, 28, 29, 30, 31] is used as a proof premise; they are cited strictly for problem context and comparison. Likewise, the classic papers and Publisher's Note [32, 33, 34, 35, 36, 37, 38, 39, 40] were not opened in full text and are cited only for historical attribution; every formula used in a proof is derived here from first principles.

### 1.3. Per-theorem prior-art comparison table

Every lemma, theorem, proposition, and corollary in this paper is classified below.

| Statement | Classification | Setting / key hypotheses | Closest prior art and exact relation |
| :--- | :--- | :--- | :--- |
| Lemma 2.1 | `independent re-derivation / rigorous certification of known result` | 1D trig. polynomial of degree $\le D$, $r > 0$, interval length $\ell \in (0,\pi]$ | Classical Remez/Lagrange-type polynomial inequality; self-contained explicit constant $\kappa_1(D,r,\ell)$ valid for all $r > 0$ (including $0 < r < 1$). |
| Lemma 2.2 | `generalization/refinement` | Polynomials of total degree $\le d$ in $(U, \overline{U})$ on $SU(3)$, $r \ge 0$, $\eta \in (0,2]$ | Standard $SU(3)/SU(2) \cong S^5$ Haar chart combined with Lemma 2.1; yields an explicit homogeneous $L^r$ ball-to-group constant $c_{SU(3)}(d,r,\eta)$ by restricting 6 of 8 angles. |
| Lemma 2.3 | `new` | Finite link set $E$, weight $e^{-S_g} \lvert P \rvert^r / D_0$, oscillation $C_g$, ratio $\Lambda_0$ | Link-by-link Tonelli iteration of Lemma 2.2 giving a $V$- and $m$-uniform lower bound on local $SU(3)$-ball probabilities despite vanishing fermion determinants as $m \to 0^+$. |
| Lemma 2.4 | `restatement of known/textbook result` | Hermitian operator on $\ell^2(\Lambda;\mathbb{C}^q)$, disjoint boxes, Radon measures on $(0,\infty)$ | Standard spectral Chebyshev/trace bound plus upper semicontinuity of vague convergence on compact subsets $[\lambda_1,\lambda_2] \subset (0,\infty)$. |
| Theorem 3.1 | `new` | Fixed $a > 0$, unsmeared staggered (even $N_t, L$) and naive ($N_t \ge 2$), $C_g < \infty$, all $r \ge 0$ | Turns the qualitative Polyakov-loop sea/islands picture of [8], [13], and [16, Sec. 5.2, Eqs. (19)–(21)] (and quenched $SU(2)$ study [25]) into a rigorous $L \to \infty$ then $m \to 0^+$ no-gap theorem at fixed $a > 0$ for dynamical quarks (including rooted $N_f = 2$, $r = 1/2$). |
| Lemma 3.2 | `new` | Even $L_s \ge 2$, $M_0 = 1$, $\alpha > 0$, Wilson and Shamir/Möbius kernels | Buffer-free quasimode bound for $s_{L_s}(H)$ and $\operatorname{sgn}(H)$ requiring no exterior kernel gap, contrasting with locality-based bounds [7]. |
| Lemma 3.3 | `generalization/refinement` | Even $L_s = 2n_s \ge 2$, $M_0 = 1$, $\alpha > 0$, $am \in (0,1]$ | 5D-to-4D effective DWF/Pauli–Villars determinant relation is known [9, Sec. 2, Eqs. (2.1), (2.26)–(2.27)], [15, Sec. II.A, Eqs. (3)–(5)]; explicit single-link degree $\le 24 L_s$ and uniform PV ratio $\Lambda_{\mathrm{PV}}(L_s,\alpha)$ are derived here. |
| Theorem 3.4 | `new` | Fixed $a > 0$, unsmeared, even $L_s \ge 2$, $M_0 = 1$, $C_g < \infty$, all $r \ge 0$ | First rigorous fixed-$a$ $L \to \infty$ then $m \to 0^+$ no-gap proof (to our knowledge) for (a) unrooted finite-$L_s$ Shamir/polar DWF ($\alpha = 1$, incl. $N_f = 2$; $\lambda_g \le \mu_{\mathrm{res}}/a$ for $\alpha \ne 1$) and (b) exact overlap valence on quenched/staggered/naive/finite-$L_s$ DWF seas. Cf. numerical DWF and overlap-on-DWF spectra in [15, Sec. III, Fig. 6] and [22] (which use smeared links and/or $2+1$ flavors). |
| Lemma 4.1 | `generalization/refinement` | Lüscher-admissible $\mathcal{A}_{\epsilon_1}$, $\epsilon_1 \in (0,1/40]$, $M_0 = 1$, complexified links | $H_W^2 \ge (1 - 30\epsilon)I$ is an independent re-derivation of [7, Eq. (2.16), App. C, Eq. (C.8)] (checked with antiperiodic temporal BCs); the complexified Combes–Thomas Hilbert–Schmidt determinant bound $\lvert f(z)\rvert \le e^M$ is adapted here for Theorem 4.3. |
| Lemma 4.2 | `independent re-derivation / rigorous certification of known result` | Holomorphic $f$ on strip $(-2\rho,1+2\rho)+i(-2\rho,2\rho)$, $f(0)=1$, $\lvert f\rvert \le e^M$ | Standard Hadamard three-circles propagation, Cauchy Taylor truncation, and Lagrange interpolation, proved with explicit constants. |
| Theorem 4.3 | `new` | Fixed $a > 0$, unsmeared exact $N_f = 2$ Neuberger overlap on $\mathcal{A}_{\epsilon_1}$ ($\epsilon_1 \le 1/40$); **conditional** on (H1)+(H2) in (a), on (H1) in (b) | Conditional no-gap lower bound for dynamical exact overlap [4] via axial-gauge holomorphic surgery, plus rigorous proof of (H2) at large Wilson $\beta_g$ giving $a\lambda_g \le C(\epsilon_1,N_t)(\ln\beta_g/\beta_g)^{1/5}$ under (H1). |
| Theorem 5.1 | `new` | Deterministic 4D continuum $H_A$ on $S^1_{\beta_T} \times \mathbb{R}^3$ (and $\mathbb{T}^3_L$), $0 < \lambda_1 < \lambda_2 < \pi T$ | Rigorous continuum PDE realization of the Polyakov-loop-island mechanism [8, 13], [16, Sec. 5.2, Eqs. (19)–(21)]: exact inner gap $\lvert H_A\rvert \ge \lambda_1$, discrete positive eigenvalues of multiplicity $\ge 2$ ($H_8$) or $\ge 4$ ($H_3$), sharp classical capacity action (classical harmonic capacity), and local $L^\infty$ stability. Distinct from uniform Dirac eigenvalue upper bounds in [39]. |
| Proposition 5.2 | `generalization/refinement` | One-loop perturbative, constant $A_0$, $m = 0$, $N_c = 3$, $N_f = 2$ | The one-loop potential is an independent re-derivation of the known Gross–Pisarski–Yaffe/Weiss formula [35, 36, 37]; the exact constrained range $[\frac{13}{32}, \frac{1}{2}]\pi^2 T^4$ on $\{P \in SU(3) : -1 \in \sigma(P)\}$ is evaluated and certified here. |
| Lemma 6.1 | `restatement of known/textbook result` | Chiral bipartite matrix $D(W)$, $m > 0$ | Standard 1- and 2-particle Schur-complement and matrix-determinant identities, recorded with exact $N_f = 2$ cancellations. |
| Theorem 6.2 | `new` | Truncated 3D hard-core $N_f = 2$ ZMZ ensemble, $r_0 > 0$, $0 < z < 1/K_1$, $\gamma \ge 0$ | Rigorous $L \to \infty$ then $m \to 0^+$ proof of $\chi_\pi^{\mathrm{ZMZ}} = O(1)$, void-probability bound, $\chi_\pi^{\mathrm{ZMZ}} - \chi_\delta^{\mathrm{ZMZ}} > 0$ (total, incl. zero modes), and $\lambda_g = 0$ for a hard-core generalization of the numerical RMM of [19, Eqs. (2), (4)] (see also [3, Eqs. (303), (326)–(327)], [11, Eqs. (18), (20)], [27, Eq. (87)], [33]). |
| Theorem 7.1 | `generalization/refinement` | Finite-$a$ Ginsparg–Wilson $N_f = 2$ QCD, $0 < am < 2$, and abstract measures | Exact GW identities re-derive known relations [5, Eqs. (10), (12)], [6, Eq. (3.1)] (cf. Eq. (4.1)), [10, Sec. II, Eqs. (4), (7)–(9), (16)–(17)], [14, 18, 20, 38]; compares with [12, Eqs. (4.10)–(4.11)], [21, 23], and [26, Sec. V.A, Eqs. (116), (123), (125)], [30, Sec. 5.1, Eqs. (24), (32)]. Adds the explicit shrinking-gap bound $\liminf \lambda_g(m)/m \le \sqrt{2C_\pi/\Delta_0 - 1}$, the $2k$-point single-trace inequality, and explicit $V \to \infty$-safe gap/non-gap counterexamples (cf. [12, Eq. (4.11)] and [24, Sec. III]). |
| Proposition 7.2 | `generalization/refinement` | Positive Borel measure $\mu_0$ on $(0,\infty)$ with $\int (\lambda^2+1)^{-3} d\mu_0 < \infty$ | Classical Stieltjes/Pringsheim analyticity criterion with a 4D-convergent third-power kernel, sharpening the analyticity-versus-flatness discussion of [24, Sec. II, Eq. (12); Sec. III] and [18]. |
| Corollary 7.3 | `new` | Vague limits $\mu_0$ from Theorems 3.1, 3.4(a) ($\alpha = 1$), 3.4(b), and 6.2 | Applies Proposition 7.2 to prove non-analyticity at $0$ of $g_3(z)$ and of the odd valence-condensate Stieltjes transform $f(m_v)$ in those four models. |

### 1.4. Context from recent lattice and analytical literature

Numerical lattice studies illustrate why finite-volume histograms alone cannot distinguish a true gap from a tiny infrared tail. In two-flavor QCD with three-step stout-smeared Möbius domain-wall fermions ($\alpha = 2$, negative Wilson mass $-1/a$) reweighted to overlap fermions, Tomiya et al. [15, Sec. II.A–B, Eqs. (3)–(5), Sec. III, Eq. (18) and Fig. 6] (see also [40]) observed strong suppression of the lowest spectral bins as $m$ decreases, with finite-volume empty bins at the lightest masses. By contrast, overlap valence spectra on $2+1$-flavor domain-wall ensembles [22], anisotropic Wilson-clover mesonic correlator studies [28, 29], and topological-response studies [31] probe the persistence and temperature dependence of $U(1)_A$ breaking and near-zero modes, as reviewed in [30, Secs. 4.2, 5.1–5.2]. On the analytical side, Aoki, Fukaya, and Taniguchi [10, Secs. III–IV, Eqs. (78), (88)–(91)] constrained the low-lying Dirac spectrum assuming analyticity of the spectral density in $\lambda$ and $m$ (see also the Comment [21] and Reply [23]), while Kanazawa and Yamamoto [11, 12], Azcoiti [14, 18], and Giordano [20, 26, 27] analyzed constraints without assuming analyticity, highlighting the role of a possible $m$-dependent near-zero peak. Our finite-spacing bounds in Sections 3–4 are numerically minuscule (e.g., $\ln(a^4 \mu_0) \sim -3 \times 10^{10}$ in the benchmark of Remark 3.5), so they are completely consistent with observing zero eigenvalues in the lowest bin of any practical finite-volume Monte Carlo simulation, while still proving $\lambda_g = 0$ mathematically in the stated fixed-$a$ limits.

---

## 2. Explicit $L^r$ Remez–Lagrange Inequality on $SU(3)$ and Local Surgery

The central obstacle in proving a rare-region no-gap bound for dynamical lattice QCD uniformly as $m \to 0^+$ and $V \to \infty$ is the fermion-determinant ratio $\det(D(U') + m)/\det(D(U) + m)$: replacing the links inside a box by a target configuration $U'$ can drive an eigenvalue close to $0$, while a naive pointwise bound using $\|(D(U)+m)^{-1}\|_{\mathrm{op}} \le m^{-1}$ diverges as $m \to 0^+$. The key observation is that, with all other links held fixed, an ultralocal Dirac determinant is a polynomial of **fixed** degree (independent of $V$ and $m$) in the entries of a single link $U_e$ and its conjugate $\overline{U_e}$. A homogeneous $L^r$ Remez-type inequality on $SU(3)$ therefore bounds the integral over a small ball $B_\eta(U_e^{(0)})$ from below by a fixed fraction of the integral over all of $SU(3)$, with **no** dependence on the polynomial's coefficients, on $V$, or on $m$.

### Lemma 2.1 (Explicit 1D $L^r$ Remez–Lagrange inequality)

Let $D \ge 0$ be an integer, $r > 0$ a real number, and $I = [a_0, a_0 + \ell] \subset \mathbb{R}$ a closed interval of length $\ell \in (0, \pi]$. For every trigonometric polynomial $T(\theta) = \sum_{k=-D}^D c_k e^{ik\theta}$ ($c_k \in \mathbb{C}$),
$$
\int_I |T(\theta)|^r \, d\theta \ge \kappa_1(D, r, \ell) \sup_{\theta \in \mathbb{R}} |T(\theta)|^r,
$$
where
$$
\kappa_1(D, r, \ell) := \frac{\ell}{4D+1} \left( \frac{(2D)! \, \ell^{2D}}{(2\pi(4D+1))^{2D}} \right)^r \ge \frac{\ell}{4D+1} \left( \frac{\ell}{5\pi e} \right)^{2Dr}.
$$

*Proof.* If $D = 0$, $T$ is constant and both expressions for $\kappa_1(0, r, \ell)$ equal $\ell$, giving equality. Assume $D \ge 1$ and set $h := \ell / (4D+1)$. The $2D+1$ closed subintervals
$$
I_j := [a_0 + 2jh, \, a_0 + (2j+1)h], \qquad j = 0, 1, \dots, 2D,
$$
are pairwise disjoint subsets of $I$ (since $a_0 + (4D+1)h = a_0 + \ell$), each of length $h$. By continuity of $|T|^r$, for each $j$ there exists $\theta_j \in I_j$ such that
$$
|T(\theta_j)|^r \le \frac{1}{h} \int_{I_j} |T(\theta)|^r \, d\theta \le \frac{1}{h} \int_I |T(\theta)|^r \, d\theta.
$$
For $0 \le j < k \le 2D$, we have $\theta_k - \theta_j \ge (2(k-j) - 1)h \ge (k-j)h$ and $\theta_k - \theta_j \le \ell \le \pi$. Writing $z_j := e^{i\theta_j}$ and applying Jordan's inequality $\sin x \ge \frac{2}{\pi} x$ on $[0, \pi/2]$ gives
$$
|z_j - z_k| = 2 \sin\!\left(\frac{|\theta_j - \theta_k|}{2}\right) \ge \frac{2}{\pi} |\theta_j - \theta_k| \ge \frac{2h}{\pi} |j - k|.
$$
In particular, $z_0, \dots, z_{2D}$ are distinct, and $\prod_{k \ne j} |z_j - z_k| \ge (2h/\pi)^{2D} j!(2D-j)!$. Consider the algebraic polynomial $Q(z) := \sum_{m=0}^{2D} c_{m-D} z^m$ of degree at most $2D$, which satisfies $|Q(e^{i\theta})| = |T(\theta)|$. By Lagrange interpolation, for every $z = e^{i\theta}$ on the unit circle, using $|z - z_k| \le 2$,
$$
|T(\theta)| = |Q(z)| \le \sum_{j=0}^{2D} |Q(z_j)| \prod_{k \ne j} \frac{|z - z_k|}{|z_j - z_k|} \le \left(\max_{0 \le j \le 2D} |T(\theta_j)|\right) \sum_{j=0}^{2D} \frac{2^{2D}}{(2h/\pi)^{2D} j!(2D-j)!}.
$$
Since $\sum_{j=0}^{2D} \frac{1}{j!(2D-j)!} = \frac{1}{(2D)!} \sum_{j=0}^{2D} \binom{2D}{j} = \frac{2^{2D}}{(2D)!}$, the sum equals
$$
\frac{(2\pi/h)^{2D}}{(2D)!} = \frac{(2\pi(4D+1))^{2D}}{(2D)! \, \ell^{2D}}.
$$
Taking the supremum over $\theta \in \mathbb{R}$, raising both sides to the power $r > 0$, and substituting $\max_j |T(\theta_j)|^r \le h^{-1} \int_I |T|^r$ yields the first inequality. For the second, $e^{2D} = \sum_{n=0}^\infty (2D)^n / n! > (2D)^{2D} / (2D)!$ and $4D + 1 \le 5D$ (for $D \ge 1$) imply
$$
\frac{(2D)!}{(2\pi(4D+1))^{2D}} > \left(\frac{2D}{2\pi e (4D+1)}\right)^{2D} = \left(\frac{D}{(4D+1)\pi e}\right)^{2D} \ge \left(\frac{1}{5\pi e}\right)^{2D}. \qquad \square
$$

### Lemma 2.2 (Explicit $L^r$ Remez–Lagrange inequality and ball volume on $SU(3)$)

Let $\mu$ denote the normalized Haar probability measure on $SU(3)$. Let $d \ge 0$ be an integer, $r \ge 0$ a real number, $\eta \in (0, 2]$, $\delta := \eta/6 \in (0, 1/3]$, and $U^{(0)} \in SU(3)$. Define
$$
c_{SU(3)}(d, 0, \eta) := \frac{8}{5\pi^8} \delta^{11},
$$
and, for $r > 0$,
$$
c_{SU(3)}(d, r, \eta) := \frac{8}{5\pi^8} \delta^5 \, \kappa_1(d, r, \delta/2)^3 \, \kappa_1(d, r, 2\delta)^3 \ge \frac{8}{5\pi^8 (4d+1)^6} \delta^{11} \left(\frac{\delta}{5\pi e}\right)^{12dr}.
$$
Then $\mu(B_\eta(U^{(0)})) \ge c_{SU(3)}(d, 0, \eta)$, and for every $r > 0$ and every polynomial $q$ of total degree at most $d$ in the $18$ variables $(U_{ab}, \overline{U_{ab}})_{1 \le a, b \le 3}$,
$$
\int_{B_\eta(U^{(0)})} |q(U)|^r \, d\mu(U) \ge c_{SU(3)}(d, r, \eta) \int_{SU(3)} |q(U)|^r \, d\mu(U).
$$

*Proof.* By left-invariance of $\mu$, the identity $\|U^{(0)} U - U^{(0)}\|_{\mathrm{op}} = \|U - I_3\|_{\mathrm{op}}$, and the fact that $\tilde q(U) := q(U^{(0)} U)$ is again a polynomial of total degree at most $d$ in $(U_{ab}, \overline{U_{ab}})$ (since $U \mapsto U^{(0)} U$ and $\overline{U} \mapsto \overline{U^{(0)}}\,\overline{U}$ are linear), we may assume $U^{(0)} = I_3$.

*Step 1 (Haar parametrization).* On $\Theta := (0, \pi/2)^3 \times (-\pi, \pi)^5$ with coordinates $(\theta_1, \theta_2, \theta_3, \alpha_1, \alpha_2, \gamma_1, \gamma_2, \gamma_3)$, set $D_\gamma := \operatorname{diag}(e^{i\gamma_1}, e^{i\gamma_2}, e^{i\gamma_3})$, $D'_\gamma := \operatorname{diag}(e^{-i(\gamma_1+\gamma_2+\gamma_3)}, 1, 1)$, and
$$
R_{12}(-\theta_2) := \begin{pmatrix} \cos\theta_2 & \sin\theta_2 & 0 \\ -\sin\theta_2 & \cos\theta_2 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \qquad
R_{23}(-\theta_3) := \begin{pmatrix} 1 & 0 & 0 \\ 0 & \cos\theta_3 & \sin\theta_3 \\ 0 & -\sin\theta_3 & \cos\theta_3 \end{pmatrix}.
$$
Define $S := D_\gamma R_{12}(-\theta_2) R_{23}(-\theta_3) D'_\gamma$ and $V := \operatorname{diag}(v, 1)$, where
$$
v := \begin{pmatrix} e^{i\alpha_1} \cos\theta_1 & -e^{-i\alpha_2} \sin\theta_1 \\ e^{i\alpha_2} \sin\theta_1 & e^{-i\alpha_1} \cos\theta_1 \end{pmatrix} \in SU(2).
$$
Explicit multiplication gives
$$
S = \begin{pmatrix}
e^{-i(\gamma_2+\gamma_3)} \cos\theta_2 & e^{i\gamma_1} \sin\theta_2 \cos\theta_3 & e^{i\gamma_1} \sin\theta_2 \sin\theta_3 \\
-e^{-i(\gamma_1+\gamma_3)} \sin\theta_2 & e^{i\gamma_2} \cos\theta_2 \cos\theta_3 & e^{i\gamma_2} \cos\theta_2 \sin\theta_3 \\
0 & -e^{i\gamma_3} \sin\theta_3 & e^{i\gamma_3} \cos\theta_3
\end{pmatrix}.
$$
Each factor of $S$ is unitary, and $\det S = \det(D_\gamma)\det(D'_\gamma) = 1$, so $S \in SU(3)$ and $\Phi(\theta) := S V \in SU(3)$. The third column $z = S e_3 = (e^{i\gamma_1}\sin\theta_2\sin\theta_3, e^{i\gamma_2}\cos\theta_2\sin\theta_3, e^{i\gamma_3}\cos\theta_3)^T$ parametrizes the open subset $S^5_0 := \{z \in S^5 \subset \mathbb{C}^3 : z_1, z_2, z_3 \notin (-\infty, 0]\}$ diffeomorphically (its complement in $S^5$ has surface measure zero). Writing $w_a = \rho r_a e^{i\gamma_a}$ in $\mathbb{C}^3 \cong \mathbb{R}^6$ with $(r_1, r_2, r_3) = (\sin\theta_2\sin\theta_3, \cos\theta_2\sin\theta_3, \cos\theta_3)$, the Euclidean volume element is $\prod_{a=1}^3 (\rho r_a \, d(\rho r_a) \, d\gamma_a) = \rho^5 \sin\theta_2 \cos\theta_2 \sin^3\theta_3 \cos\theta_3 \, d\rho \, d\theta_2 \, d\theta_3 \, d\gamma_1 \, d\gamma_2 \, d\gamma_3$, whose angular integral is $\frac{1}{2} \cdot \frac{1}{4} \cdot (2\pi)^3 = \pi^3$; thus the normalized $SO(6)$-invariant measure on $S^5$ is $d\sigma_{S^5} = \pi^{-3} \sin\theta_2 \cos\theta_2 \sin^3\theta_3 \cos\theta_3 \, d\theta_2 \, d\theta_3 \, d\gamma_1 \, d\gamma_2 \, d\gamma_3$. Similarly, identifying $SU(2)$ with $S^3 \subset \mathbb{C}^2$ via its first column $(e^{i\alpha_1}\cos\theta_1, e^{i\alpha_2}\sin\theta_1)^T$ (left multiplication by $SU(2)$ acts isometrically on $\mathbb{C}^2$), the normalized Haar measure on $SU(2)$ is $d\mu_{SU(2)} = (2\pi^2)^{-1} \sin\theta_1 \cos\theta_1 \, d\theta_1 \, d\alpha_1 \, d\alpha_2$ (since $\frac{1}{2}(2\pi)^2 = 2\pi^2$).

Writing $S = S(z)$ for $z \in S^5_0$, define the probability measure $\nu$ on $SU(3)$ by $\int f \, d\nu = \int_{S^5_0} \int_{SU(2)} f(S(z)\operatorname{diag}(v,1)) \, d\mu_{SU(2)}(v) \, d\sigma_{S^5}(z)$ for $f \in C(SU(3))$. For any $g \in SU(3)$ and $\sigma_{S^5}$-a.e. $z \in S^5_0$ (so that $gz \in S^5_0$), we have $S(gz)^\dagger g S(z) e_3 = S(gz)^\dagger g z = e_3$; since $S(gz)^\dagger g S(z) \in SU(3)$, it equals $\operatorname{diag}(h(g,z), 1)$ for some $h(g,z) \in SU(2)$. Left-invariance of $\mu_{SU(2)}$ and $SU(3)$-invariance of $\sigma_{S^5}$ then give $\int f(gU) \, d\nu(U) = \int f(U) \, d\nu(U)$. By uniqueness of normalized Haar measure, $\nu = \mu$, so
$$
\int_{SU(3)} f(U) \, d\mu(U) = \frac{1}{2\pi^5} \int_\Theta f(\Phi(\theta)) \, J(\theta) \, d^8\theta, \qquad J(\theta) := \sin\theta_1 \cos\theta_1 \sin\theta_2 \cos\theta_2 \sin^3\theta_3 \cos\theta_3.
$$
(As an independent cross-check, `verify.py` certifies the exact $3 \times 3$ and $5 \times 5$ block-triangular Maurer–Cartan Jacobian of $\Phi$ symbolically and confirms $\int_\Theta J \, d^8\theta = 2\pi^5$.)

*Step 2 (Trigonometric degree).* By inspection, $S$ depends only on $(\theta_2, \theta_3, \gamma_1, \gamma_2, \gamma_3)$ and each entry of $S$ has trigonometric degree at most $1$ in each of those five angles, while $V$ depends only on the disjoint set $(\theta_1, \alpha_1, \alpha_2)$ and each entry of $V$ has trigonometric degree at most $1$ in each of those three angles. Therefore every entry of $U = SV$ and of $\overline{U}$ is a trigonometric polynomial of degree at most $1$ in each of the eight angles separately (also verified symbolically in `verify.py`). Consequently, for any polynomial $q$ of total degree at most $d$ in $(U_{ab}, \overline{U_{ab}})$, fixing any seven angles makes $q(\Phi(\theta))$ a trigonometric polynomial of degree at most $d$ in the remaining angle.

*Step 3 (Six-angle box inside $B_\eta(I_3)$).* Set $\Theta_6 := (0, \pi/2)^3 \times (-\pi, \pi)^3$ for $x = (\theta_1, \theta_2, \theta_3, \alpha_1, \gamma_2, \gamma_3)$, and define
$$
\mathcal{Q}_\delta := [\delta/2, \delta]^3 \times [-\delta, \delta]^3 \subset \Theta_6,
$$
leaving $(\alpha_2, \gamma_1) \in (-\pi, \pi)^2$ unrestricted. For every $x \in \mathcal{Q}_\delta$ and $(\alpha_2, \gamma_1) \in (-\pi, \pi)^2$:
- Since $D_\gamma D'_\gamma = \operatorname{diag}(e^{-i(\gamma_2+\gamma_3)}, e^{i\gamma_2}, e^{i\gamma_3})$ (the phase $\gamma_1$ cancels) and $|e^{it} - 1| \le |t|$, we have $\|D_\gamma D'_\gamma - I_3\|_{\mathrm{op}} \le \max(|\gamma_2+\gamma_3|, |\gamma_2|, |\gamma_3|) \le 2\delta$.
- Each $R_{12}(-\theta_2)$, $R_{23}(-\theta_3)$ has eigenvalues $1, e^{\pm i\theta_j}$, so $\|R_{12}(-\theta_2) - I_3\|_{\mathrm{op}} \le \theta_2 \le \delta$ and $\|R_{23}(-\theta_3) - I_3\|_{\mathrm{op}} \le \theta_3 \le \delta$. Hence
  $$
  \|S - I_3\|_{\mathrm{op}} \le \|R_{12}(-\theta_2) R_{23}(-\theta_3) - I_3\|_{\mathrm{op}} + \|D_\gamma D'_\gamma - I_3\|_{\mathrm{op}} \le \delta + \delta + 2\delta = 4\delta.
  $$
- For $V$, $\|V - I_3\|_F^2 = \operatorname{Tr}(2I_3 - V - V^\dagger) = 4(1 - \cos\alpha_1 \cos\theta_1)$. Since $1 - \cos\alpha_1 \cos\theta_1 = (1 - \cos\alpha_1) + \cos\alpha_1(1 - \cos\theta_1) \le \frac{1}{2}\alpha_1^2 + \frac{1}{2}\theta_1^2 \le \delta^2$, we obtain $\|V - I_3\|_{\mathrm{op}} \le \|V - I_3\|_F \le 2\delta$.
- Therefore $\|U - I_3\|_{\mathrm{op}} \le \|(S - I_3)V\|_{\mathrm{op}} + \|V - I_3\|_{\mathrm{op}} \le 4\delta + 2\delta = 6\delta = \eta$, so $\Phi(\mathcal{Q}_\delta \times (-\pi, \pi)^2) \subset B_\eta(I_3)$.

Moreover, on $\mathcal{Q}_\delta$, since $\delta \le 1/3 < \pi/4$, we have $\sin\theta_j \ge \sin(\delta/2) \ge \frac{2}{\pi}(\delta/2) = \delta/\pi$ and $\cos\theta_j \ge \cos(1/3) \ge 1 - \frac{1}{2}(1/3)^2 = 17/18$ for $j = 1, 2, 3$. Since $(17/18)^3 = 4913/5832 > 4/5$,
$$
J(x) \ge \frac{4}{5} \left(\frac{\delta}{\pi}\right)^5 \qquad \text{for all } x \in \mathcal{Q}_\delta.
$$
Also $\int_{\Theta_6} J(y) \, dy = \frac{1}{2} \cdot \frac{1}{2} \cdot \frac{1}{4} \cdot (2\pi)^3 = \frac{\pi^3}{2}$.

*Step 4 (Iterated integration).* For $r = 0$, the Lebesgue measure of $\mathcal{Q}_\delta$ is $(\delta/2)^3 (2\delta)^3 = \delta^6$, so
$$
\mu(B_\eta(I_3)) \ge \frac{1}{2\pi^5} (2\pi)^2 \cdot \frac{4}{5} \left(\frac{\delta}{\pi}\right)^5 \delta^6 = \frac{8}{5\pi^8} \delta^{11}.
$$
For $r > 0$, fix $(\alpha_2, \gamma_1) \in (-\pi, \pi)^2$ and write $F(x_1, \dots, x_6) := |q(\Phi(x; \alpha_2, \gamma_1))|^r$ and $\mathcal{Q}_\delta = I_1 \times \dots \times I_6$, where $|I_1| = |I_2| = |I_3| = \delta/2 \le 1/6 < \pi$ and $|I_4| = |I_5| = |I_6| = 2\delta \le 2/3 < \pi$. Fix any point $y = (y_1, \dots, y_6) \in \Theta_6$. Applying Lemma 2.1 successively in $x_6, x_5, \dots, x_1$ and bounding each supremum from below by its value at $y_k$ (so that at every step the remaining integrand is the $r$-th power of the modulus of a trigonometric polynomial of degree $\le d$ in the next variable) gives
$$
\int_{\mathcal{Q}_\delta} F(x) \, dx \ge \kappa_1(d, r, \delta/2)^3 \, \kappa_1(d, r, 2\delta)^3 \, F(y).
$$
Taking the supremum over $y \in \Theta_6$ and using $\int_{\Theta_6} F(y) J(y) \, dy \le \frac{\pi^3}{2} \sup_{y \in \Theta_6} F(y)$, we obtain
$$
\int_{\mathcal{Q}_\delta} F(x) J(x) \, dx \ge \frac{4}{5}\left(\frac{\delta}{\pi}\right)^5 \cdot \frac{2}{\pi^3} \, \kappa_1(d, r, \delta/2)^3 \, \kappa_1(d, r, 2\delta)^3 \int_{\Theta_6} F(y) J(y) \, dy = c_{SU(3)}(d, r, \eta) \int_{\Theta_6} F(y) J(y) \, dy.
$$
Multiplying by $(2\pi^5)^{-1}$ and integrating over $(\alpha_2, \gamma_1) \in (-\pi, \pi)^2$ by Tonelli's theorem gives the stated inequality. Finally, inserting the simplified bound of Lemma 2.1 and noting $(\delta/2)^3 (2\delta)^3 = \delta^6$ and $((\delta/2)(2\delta))^{6dr} = \delta^{12dr}$ yields the simplified lower bound on $c_{SU(3)}(d, r, \eta)$. $\square$

### Lemma 2.3 (Uniform local-surgery probability bound and $SU(3)$ gauge oscillation)

Let $E$ be a finite set, let $\mu_E := \bigotimes_{e \in E} \mu$ on $SU(3)^E$, and consider a probability measure $d\mathbb{P}(U) = Z^{-1} e^{-S_g(U)} |P(U)|^r D_0(U)^{-1} \, d\mu_E(U)$ with $r \ge 0$ (interpreting $|P|^0 \equiv 1$) and $0 < Z < \infty$. Assume:
1. $S_g : SU(3)^E \to \mathbb{R}$ is measurable and has single-link oscillation at most $C_g \ge 0$: whenever $U, U' \in SU(3)^E$ differ on at most one link, $|S_g(U) - S_g(U')| \le C_g$.
2. $D_0 : SU(3)^E \to (0, \infty)$ is measurable and satisfies $D_0(U') / D_0(U) \le \Lambda_0$ (for some $\Lambda_0 \ge 1$) whenever $U, U'$ differ on at most one link.
3. If $r > 0$, then $P : SU(3)^E \to \mathbb{C}$ is measurable and, for each $e \in E$ with all other links fixed, $U_e \mapsto P(U)$ is a polynomial of total degree at most $d$ in $(U_{e,ab}, \overline{U_{e,ab}})$.

Then for every subset $E_{\mathrm{in}} \subset E$ of cardinality $K = |E_{\mathrm{in}}|$, every target family $(U_e^{(0)})_{e \in E_{\mathrm{in}}} \in SU(3)^{E_{\mathrm{in}}}$, and every $\eta \in (0, 2]$,
$$
\mathbb{P}\!\left(\forall e \in E_{\mathrm{in}}, \; U_e \in B_\eta(U_e^{(0)})\right) \ge \left( e^{-C_g} \Lambda_0^{-1} c_{SU(3)}(d, r, \eta) \right)^K.
$$
In addition, for every $U \in SU(3)$, $\operatorname{Re}\operatorname{Tr} U \in [-3/2, 3]$, so $s(U) := 1 - \frac{1}{3}\operatorname{Re}\operatorname{Tr} U \in [0, 3/2]$. On a four-dimensional torus $\Lambda = \mathbb{Z}_{N_t} \times \mathbb{Z}_L^3$ with $N_t, L \ge 2$, the Wilson gauge action $S_g(U) = \beta_g \sum_p s(U_p)$ satisfies condition 1 with $C_g = 9|\beta_g|$, and any plaquette-plus-$1\times 2$-rectangle action $S_g(U) = \beta_g \bigl(c_0 \sum_p s(U_p) + c_1 \sum_{\mathrm{rect}} s(U_{\mathrm{rect}})\bigr)$ satisfies condition 1 with $C_g = 9|\beta_g|(|c_0| + 3|c_1|)$.

*Proof.* Write $w(U) := e^{-S_g(U)} |P(U)|^r D_0(U)^{-1}$ and enumerate $E_{\mathrm{in}} = \{e_1, \dots, e_K\}$, setting $A_j := B_\eta(U_{e_j}^{(0)})$. Fix any $j \in \{1, \dots, K\}$ and fix all links $U_{\ne e_j}$. Let $s_- := \inf_{U_{e_j}} S_g(U)$, $s_+ := \sup_{U_{e_j}} S_g(U)$, $d_- := \inf_{U_{e_j}} D_0(U)$, and $d_+ := \sup_{U_{e_j}} D_0(U)$. By conditions 1 and 2, $s_+ - s_- \le C_g$ and $d_+ / d_- \le \Lambda_0$ (with $0 < d_- \le d_+ < \infty$). Applying Lemma 2.2 gives
$$
\begin{aligned}
\int_{A_j} w(U) \, d\mu(U_{e_j})
&\ge e^{-s_+} d_+^{-1} \int_{A_j} |P(U)|^r \, d\mu(U_{e_j}) \\
&\ge e^{-s_+} d_+^{-1} c_{SU(3)}(d, r, \eta) \int_{SU(3)} |P(U)|^r \, d\mu(U_{e_j}) \\
&\ge e^{-C_g} \Lambda_0^{-1} c_{SU(3)}(d, r, \eta) \int_{SU(3)} w(U) \, d\mu(U_{e_j}).
\end{aligned}
$$
Integrating sequentially over $e_1, \dots, e_K$ and $E \setminus E_{\mathrm{in}}$ via Tonelli's theorem replaces each $A_j$ by $SU(3)$ at cost $e^{-C_g} \Lambda_0^{-1} c_{SU(3)}(d, r, \eta)$, yielding $\int_{\prod_j A_j \times SU(3)^{E \setminus E_{\mathrm{in}}}} w \, d\mu_E \ge (e^{-C_g} \Lambda_0^{-1} c_{SU(3)}(d, r, \eta))^K Z$. Dividing by $Z$ gives the probability bound.

For the trace bound, let $e^{i\vartheta_1}, e^{i\vartheta_2}, e^{-i(\vartheta_1+\vartheta_2)}$ be the eigenvalues of $U \in SU(3)$. Clearly $\operatorname{Re}\operatorname{Tr} U \le 3$, and expanding $|1 + e^{i\vartheta_1} + e^{-i\vartheta_2}|^2 = 3 + 2(\cos\vartheta_1 + \cos\vartheta_2 + \cos(\vartheta_1 + \vartheta_2)) \ge 0$ gives $\operatorname{Re}\operatorname{Tr} U \ge -3/2$ (attained at $\vartheta_1 = \vartheta_2 = 2\pi/3$). On $\Lambda$ with $N_t, L \ge 2$, a given link $e = (x, \mu)$ belongs to $2$ unoriented plaquettes in each of the $3$ planes $(\mu, \nu)$ ($\nu \ne \mu$), hence $6$ plaquettes in total, and to at most $6$ unoriented $1 \times 2$ rectangles in each of the $3$ planes ($4$ with long side along $\mu$ and $2$ with short side along $\mu$; when $N_t = 2$ or $L = 2$ a link may appear twice in the same rectangle, which only reduces the number of distinct rectangles containing it), hence at most $18$ rectangles. Since each $s(U_\ell)$ varies by at most $3/2$, we obtain $6 \cdot \frac{3}{2} = 9$ and $18 \cdot \frac{3}{2} = 27 = 9 \cdot 3$. $\square$

### Lemma 2.4 (Disjoint-box spectral count and vague-limit persistence)

1. Let $\Lambda = \mathbb{Z}_{N_t} \times \mathbb{Z}_L^3$ with lattice spacing $a > 0$ and four-volume $V_4 = a^4 N_t L^3$. Let $H(U)$ be a measurable family of Hermitian operators on $\mathcal{H} = \ell^2(\Lambda; \mathbb{C}^q)$ under a probability measure $\mathbb{P}_{L,m}$, and let $\mu_{L,m}(B) := V_4^{-1} \mathbb{E}_{L,m}[\operatorname{Tr} \mathbf{1}_B(H(U))]$ for Borel $B \subset (0, \infty)$. Fix $0 < \lambda_1 < \lambda_2$, $\lambda_0 := (\lambda_1 + \lambda_2)/2$, $\rho := (\lambda_2 - \lambda_1)/2$, and an integer $M \in \{1, \dots, L\}$. Let $\{B_\alpha\}_{\alpha=1}^{\lfloor L/M \rfloor^3}$ be pairwise disjoint spatial cubes of side $M$ in $\mathbb{Z}_L^3$, and define the measurable event
   $$
   \mathcal{E}_\alpha := \left\{ U : \exists \psi \in \mathcal{H}, \; \operatorname{supp}\psi \subset \mathbb{Z}_{N_t} \times B_\alpha, \; \|\psi\|_2 = 1, \; \|(H(U) - \lambda_0 I)\psi\|_2 \le \frac{\rho}{\sqrt{2}} \right\}.
   $$
   If $\mathbb{P}_{L,m}(\mathcal{E}_\alpha) \ge p$ for every $\alpha$, then
   $$
   \mu_{L,m}([\lambda_1, \lambda_2]) \ge \frac{\lfloor L/M \rfloor^3}{2 a^4 N_t L^3} \, p.
   $$
2. More generally, let $(\mu_{L,m})$ be positive Radon measures on $(0, \infty)$ satisfying $\sup_{L,m} \mu_{L,m}((0,\infty)) < \infty$ (for $L$ in an unbounded subset of $(0,\infty)$ and $m \in (0, m_0)$). Then vague limit points exist as $L \to \infty$ (for each $m$) and as $m \to 0^+$. If $0 < \lambda_1 < \lambda_2$ and
   $$
   \liminf_{m \to 0^+} \liminf_{L \to \infty} \mu_{L,m}([\lambda_1, \lambda_2]) \ge c,
   $$
   then for any choice of vague limit point $\mu_m$ of $(\mu_{L,m})$ as $L \to \infty$ (for each $m$) and any vague limit point $\mu_0$ of $(\mu_m)$ as $m \to 0^+$, we have $\mu_0([\lambda_1, \lambda_2]) \ge c$.

*Proof.* (1) Note that $\mathcal{E}_\alpha$ is measurable because it equals $\{U : \lambda_{\min}(P_\alpha (H(U) - \lambda_0 I)^2 P_\alpha|_{\operatorname{ran} P_\alpha}) \le \rho^2/2\}$, where $P_\alpha$ is the orthogonal projection onto $\ell^2(\mathbb{Z}_{N_t} \times B_\alpha; \mathbb{C}^q)$ and $\lambda_{\min}$ is continuous on Hermitian matrices. Fix $U$, set $\Pi := \mathbf{1}_{[\lambda_1, \lambda_2]}(H(U))$, and for each $\alpha$ with $U \in \mathcal{E}_\alpha$ choose a witnessing unit vector $\psi_\alpha$. Because the cubes $B_\alpha$ are pairwise disjoint, $\{\psi_\alpha : U \in \mathcal{E}_\alpha\}$ is an orthonormal family in $\mathcal{H}$. Since $|\lambda - \lambda_0| > \rho$ for all $\lambda \notin [\lambda_1, \lambda_2]$, the spectral theorem gives
$$
\langle \psi_\alpha, (I - \Pi)\psi_\alpha \rangle \le \frac{1}{\rho^2} \langle \psi_\alpha, (H(U) - \lambda_0 I)^2 (I - \Pi)\psi_\alpha \rangle \le \frac{\|(H(U) - \lambda_0 I)\psi_\alpha\|_2^2}{\rho^2} \le \frac{1}{2},
$$
so $\langle \psi_\alpha, \Pi \psi_\alpha \rangle \ge 1/2$. Since $\Pi \ge 0$, extending $\{\psi_\alpha : U \in \mathcal{E}_\alpha\}$ to an orthonormal basis of $\mathcal{H}$ gives $\operatorname{Tr} \Pi \ge \sum_{\alpha : U \in \mathcal{E}_\alpha} \langle \psi_\alpha, \Pi \psi_\alpha \rangle \ge \frac{1}{2} \sum_\alpha \mathbf{1}_{\mathcal{E}_\alpha}(U)$. Taking expectations (no independence among the $\mathcal{E}_\alpha$ is needed) and dividing by $V_4$ proves (1).

(2) Since $C_0((0,\infty))$ is separable and the total masses are uniformly bounded, the Banach–Alaoglu and Riesz representation theorems guarantee sequential weak-$^*$ (hence vague) limit points as $L \to \infty$ and then as $m \to 0^+$. For each integer $n \ge 1$, set $\delta_n := \min(\lambda_1/2, 1/n)$ and pick a continuous piecewise-linear function $\varphi_n \in C_c((0,\infty))$ with $0 \le \varphi_n \le 1$, $\varphi_n \equiv 1$ on $[\lambda_1, \lambda_2]$, and $\operatorname{supp}\varphi_n \subset [\lambda_1 - \delta_n, \lambda_2 + \delta_n]$. Then $\int \varphi_n \, d\mu_{L,m} \ge \mu_{L,m}([\lambda_1, \lambda_2])$, so passing to any vague limit point $\mu_m$ as $L \to \infty$ yields $\int \varphi_n \, d\mu_m \ge \liminf_{L\to\infty} \mu_{L,m}([\lambda_1, \lambda_2])$. Passing to any vague limit point $\mu_0$ as $m \to 0^+$ yields $\int \varphi_n \, d\mu_0 \ge c$ for every $n \ge 1$. Since $\varphi_n \downarrow \mathbf{1}_{[\lambda_1, \lambda_2]}$ pointwise and $\varphi_1 \in L^1(\mu_0)$, dominated convergence gives $\mu_0([\lambda_1, \lambda_2]) \ge c$. $\square$

---

## 3. Finite-Spacing No-Gap Theorems: Staggered, Naive, Finite-$L_s$ Domain-Wall, and Overlap Valence

Throughout Sections 3 and 4, let $\Lambda = \mathbb{Z}_{N_t} \times \mathbb{Z}_L^3$ with $N_t \ge 2$, lattice spacing $a > 0$ (so $T = (a N_t)^{-1}$), and directed link set $E = \Lambda \times \{0, 1, 2, 3\}$. Write $x = (t, \mathbf{x}) = (t, x_1, x_2, x_3)$ with $t \in \{0, \dots, N_t - 1\}$ and $x_j \in \mathbb{Z}_L$. Define the antiperiodic temporal sign $s_0(t, \mathbf{x}) := -1$ if $t = N_t - 1$ and $+1$ otherwise, and $s_j(x) := +1$ for $j \in \{1, 2, 3\}$. For $U \in SU(3)^E$, the covariant forward shift $T_\mu(U)$ is defined by
$$
(T_\mu(U)\psi)(x) := s_\mu(x) U_\mu(x) \psi(x + \hat\mu), \qquad (T_\mu(U)^\dagger \psi)(x) = s_\mu(x - \hat\mu) U_\mu(x - \hat\mu)^\dagger \psi(x - \hat\mu),
$$
acting trivially on any spin index. Each $T_\mu(U)$ is unitary.

For an integer $R \ge 2$ and $L \ge R + 1$, define the 1D Dirichlet sine envelope $g : \mathbb{Z}_L \to \mathbb{R}$ by $g(k) := \sqrt{2/R} \sin(\pi k / R)$ for $k \in \{1, \dots, R-1\}$ and $g(k) := 0$ otherwise (the residues $0, 1, \dots, R$ are distinct modulo $L$). Using $\sum_{k=0}^{R-1} \cos(2\pi k / R) = 0$ for $R \ge 2$, we have
$$
\|g\|_2^2 = \frac{2}{R} \sum_{k=1}^{R-1} \sin^2\!\left(\frac{\pi k}{R}\right) = \frac{1}{R} \sum_{k=0}^{R-1} \left(1 - \cos\frac{2\pi k}{R}\right) = 1.
$$
Its symmetric difference $(dg)(k) := \frac{1}{2}(g(k+1) - g(k-1))$ vanishes outside $\{0, \dots, R\}$, equals $\pm \frac{1}{2} g(1)$ at $k = 0, R$, and equals $\sqrt{2/R} \cos(\pi k / R) \sin(\pi/R)$ for $1 \le k \le R-1$. Since $\sum_{k=1}^{R-1} \cos^2(\pi k / R) = (R-1) - R/2 = (R-2)/2$,
$$
\|dg\|_2^2 = \frac{2}{R} \sin^2\!\left(\frac{\pi}{R}\right) \left(\frac{1}{4} + \frac{1}{4} + \frac{R-2}{2}\right) = \frac{R-1}{R} \sin^2\!\left(\frac{\pi}{R}\right) < \left(\frac{\pi}{R}\right)^2.
$$
Its forward difference satisfies $g(k+1) - g(k) = 2\sqrt{2/R} \sin(\frac{\pi}{2R}) \cos(\frac{\pi(2k+1)}{2R})$ for $0 \le k \le R-1$ and $0$ otherwise; since $\sum_{k=0}^{R-1} \cos(\frac{\pi(2k+1)}{R}) = \operatorname{Re}\bigl(e^{i\pi/R} \sum_{k=0}^{R-1} e^{2\pi i k / R}\bigr) = 0$,
$$
\sum_{k \in \mathbb{Z}_L} |g(k+1) - g(k)|^2 = \frac{8}{R} \sin^2\!\left(\frac{\pi}{2R}\right) \cdot \frac{R}{2} = 4 \sin^2\!\left(\frac{\pi}{2R}\right) < \left(\frac{\pi}{R}\right)^2.
$$
For any base point $\mathbf{x}_0 \in \mathbb{Z}_L^3$, let $B := \mathbf{x}_0 + \{1, \dots, R-1\}^3$ (side $R - 1$) and let $E_{\mathrm{in}}(B) \subset E$ be the set of all links $(x, \mu)$ having at least one endpoint in $\mathbb{Z}_{N_t} \times B$. Because $L \ge R + 1$, $E_{\mathrm{in}}(B)$ consists of $N_t (R-1)^3$ temporal links and, in each spatial direction $j \in \{1, 2, 3\}$, $N_t R (R-1)^2$ spatial links, so
$$
K(N_t, R) := |E_{\mathrm{in}}(B)| = N_t (R-1)^2 (4R - 1).
$$
For any $\theta \in \mathbb{R}$, define the Polyakov-loop-island target links on $E_{\mathrm{in}}(B)$ by
$$
U_0^{(0)}(x) := W(\phi) := \operatorname{diag}(e^{i\phi}, e^{-i\phi}, 1) \in SU(3), \qquad \phi := -\frac{\pi}{N_t} + \theta, \qquad U_j^{(0)}(x) := I_3 \quad (j = 1, 2, 3),
$$
and the normalized scalar-color wavepacket supported on $\mathbb{Z}_{N_t} \times B$,
$$
\psi_0(t, \mathbf{x}) := N_t^{-1/2} e^{i\pi t / N_t} f(\mathbf{x}) e_1, \qquad f(\mathbf{x}) := \prod_{j=1}^3 g(x_j - x_{0,j}), \qquad e_1 = (1, 0, 0)^T \in \mathbb{C}^3.
$$
Then $\|\psi_0\|_2 = 1$. Whenever a configuration $U^{(0)}$ takes these target values on $E_{\mathrm{in}}(B)$, we have $(T_0(U^{(0)})\psi_0)(t, \mathbf{x}) = e^{i\theta} \psi_0(t, \mathbf{x})$ for all $t \in \{0, \dots, N_t - 1\}$ (for $t = N_t - 1$, $s_0(N_t - 1) e^{i\phi} e^0 = -e^{i\phi} = e^{i\pi} e^{i\phi} = e^{i\theta} e^{i\pi(N_t-1)/N_t}$), and hence $T_0(U^{(0)})^\dagger \psi_0 = e^{-i\theta} \psi_0$ by unitarity of $T_0(U^{(0)})$.

### Theorem 3.1 (Finite-spacing no-gap theorem for staggered and naive lattice QCD)

Fix $a > 0$, $r \ge 0$, and a measurable gauge action $S_g$ on $SU(3)^E$ with single-link oscillation at most $C_g < \infty$ (uniformly in $L$). Consider either:
- **Staggered fermions** [32]: even $N_t \ge 2$, even $L$, $\mathcal{H} = \ell^2(\Lambda; \mathbb{C}^3)$, $d = 6$, and $D_{\mathrm{st}}(U) := \frac{1}{2a} \sum_{\mu=0}^3 \eta_\mu (T_\mu(U) - T_\mu(U)^\dagger)$, where $\eta_0(x) = 1$, $\eta_1(x) = (-1)^t$, $\eta_2(x) = (-1)^{t+x_1}$, $\eta_3(x) = (-1)^{t+x_1+x_2}$; or
- **Naive fermions**: any integer $N_t \ge 2$, any integer $L$, $\mathcal{H} = \ell^2(\Lambda; \mathbb{C}^4 \otimes \mathbb{C}^3)$, $d = 24$, and $D_{\mathrm{nv}}(U) := \frac{1}{2a} \sum_{\mu=0}^3 \gamma_\mu (T_\mu(U) - T_\mu(U)^\dagger)$.

For $m > 0$, equip $SU(3)^E$ with the Gibbs measure $d\mathbb{P}_{L,m}(U) \propto e^{-S_g(U)} [\det(D(U) + m I)]^r \, d\mu_E(U)$ (for staggered fermions, $r = 1/2$ is rooted $N_f = 2$, $r = 1$ is one unrooted staggered field of four tastes, and $r = 2$ is two unrooted fields; $r = 0$ is quenched). Let $\mu_{L,m}$ be the averaged positive spectral measure of $H(U) := -i D(U)$ per unit four-volume $V_4 = a^4 N_t L^3$. Then for every $0 < \lambda_1 < \lambda_2 \le 1/a$, setting $\hat\rho := a(\lambda_2 - \lambda_1)/2 \in (0, 1/2)$, $R := \lceil 2\sqrt{6}\pi / \hat\rho \rceil \ge 31$, $\eta := \hat\rho / (8\sqrt{2}) \in (0, 2)$, and $K := N_t (R-1)^2 (4R-1)$, we have for all admissible $L \ge R + 1$ and all $m > 0$,
$$
\mu_{L,m}([\lambda_1, \lambda_2]) \ge \frac{\lfloor L/(R-1) \rfloor^3}{2 a^4 N_t L^3} \left( e^{-C_g} c_{SU(3)}(d, r, \eta) \right)^K.
$$
Consequently, for every vague limit point $\mu_m$ of $(\mu_{L,m})$ as $L \to \infty$ and every vague limit point $\mu_0$ of $(\mu_m)$ as $m \to 0^+$,
$$
\mu_0([\lambda_1, \lambda_2]) \ge \frac{1}{2 a^4 N_t (R-1)^3} \left( e^{-C_g} c_{SU(3)}(d, r, \eta) \right)^K > 0.
$$
In particular, $(0, 1/a] \subset \operatorname{supp}(\mu_0)$ and $\lambda_g = 0$ (excluding exact zero modes). If $\mu_{L,m}$ is normalized per taste (divided by $4$ for staggered or $16$ for naive), the bound divides by the same factor and remains strictly positive.

*Proof.* First verify positivity and polynomial degree of $\det(D(U) + m I)$. Since $\eta_\mu(x)$ is independent of $x_\mu$, $D_{\mathrm{st}}(U)$ is skew-Hermitian, and for even $N_t, L$ it anticommutes with $\varepsilon(x) := (-1)^{t+x_1+x_2+x_3}$; likewise $D_{\mathrm{nv}}(U)$ is skew-Hermitian and anticommutes with $\gamma_5$. Thus nonzero eigenvalues of $D(U)$ occur in $\pm i\lambda$ pairs, so $\det(D(U) + m I) = m^{n_0} \prod_{\lambda > 0} (\lambda^2 + m^2) > 0$ for every $U \in SU(3)^E$ and $m > 0$, and $0 < Z_{L,m} < \infty$ (since $|S_g(U) - S_g(I)| \le |E| C_g$ on $SU(3)^E$ and $\det(D+mI)$ is continuous and positive). Because $N_t, L \ge 2$, each link $e = (x, \mu)$ connects two distinct sites $x$ and $x + \hat\mu$: $U_e$ enters linearly in the $q$ rows indexed by $x$ ($q = 3$ staggered, $q = 12$ naive), $U_e^\dagger$ enters linearly in the $q$ rows indexed by $x + \hat\mu$, and no other row depends on $U_e$. By the Leibniz expansion of the determinant, $U_e \mapsto \det(D(U) + m I)$ is a polynomial of total degree at most $d = 2q$ in $(U_{e,ab}, \overline{U_{e,ab}})$.

Next, set $\hat\lambda_0 := a(\lambda_1 + \lambda_2)/2 \in (0, 1)$ and $\theta := \arcsin(\hat\lambda_0) \in (0, \pi/2)$. Fix a cube $B = \mathbf{x}_0 + \{1, \dots, R-1\}^3$ and take $\psi := \psi_0$ (staggered) or $\psi := \chi_+ \otimes \psi_0$ (naive), where $\chi_+ \in \mathbb{C}^4$ is a unit spinor with $\gamma_0 \chi_+ = \chi_+$. Suppose $U \in SU(3)^E$ satisfies $\|U_e - U_e^{(0)}\|_{\mathrm{op}} \le \eta$ for all $e \in E_{\mathrm{in}}(B)$, and let $U^{(0)}$ equal the target links on $E_{\mathrm{in}}(B)$ and $I_3$ elsewhere. Write $\hat H := a H$. Because $\eta_0 = 1$ (resp. $\gamma_0 \chi_+ = \chi_+$) and $-\frac{i}{2}(T_0(U^{(0)}) - T_0(U^{(0)})^\dagger)\psi_0 = \sin(\theta)\psi_0 = \hat\lambda_0 \psi_0$, we have
$$
(\hat H(U^{(0)}) - \hat\lambda_0 I)\psi = \sum_{j=1}^3 K_j \psi,
$$
where $K_j := -i \eta_j \partial_j^{\mathrm{sym}}$ (staggered) or $K_j := -i \gamma_j \partial_j^{\mathrm{sym}}$ (naive), with $(\partial_j^{\mathrm{sym}} \psi)(x) := \frac{1}{2}(\psi(x+\hat j) - \psi(x-\hat j))$. Each $K_j$ is Hermitian, and $K_j K_k + K_k K_j = 0$ for $j \ne k$ (for staggered, if $j < k$ then $\eta_k(x \pm \hat j) = -\eta_k(x)$ and $\eta_j(x \pm \hat k) = \eta_j(x)$; for naive, $\{\gamma_j, \gamma_k\} = 0$). Hence $\langle K_j \psi, K_k \psi \rangle + \langle K_k \psi, K_j \psi \rangle = 0$ for $j \ne k$, giving
$$
\|(\hat H(U^{(0)}) - \hat\lambda_0 I)\psi\|_2^2 = \sum_{j=1}^3 \|K_j \psi\|_2^2 = 3 \|dg\|_2^2 = \frac{3(R-1)}{R} \sin^2\!\left(\frac{\pi}{R}\right) < \frac{3\pi^2}{R^2}.
$$
For the perturbation, since $\operatorname{supp}\psi \subset \mathbb{Z}_{N_t} \times B$, evaluating $(T_\mu(U) - T_\mu(U^{(0)}))\psi$ and $(T_\mu(U)^\dagger - T_\mu(U^{(0)})^\dagger)\psi$ accesses only links in $E_{\mathrm{in}}(B)$, so each has $\ell^2$-norm at most $\eta \|\psi\|_2 = \eta$. Therefore
$$
\|(\hat H(U) - \hat H(U^{(0)}))\psi\|_2 \le \sum_{\mu=0}^3 \frac{1}{2}(\eta + \eta) = 4\eta.
$$
By our choice of $R$ and $\eta$, $\sqrt{3}\pi / R \le \hat\rho / (2\sqrt{2})$ and $4\eta = \hat\rho / (2\sqrt{2})$, so $\|(H(U) - \lambda_0 I)\psi\|_2 \le \rho / \sqrt{2}$ (with $\lambda_0 = \hat\lambda_0 / a$, $\rho = \hat\rho / a$). Also $\hat\rho < 1/2$ implies $R \ge \lceil 4\sqrt{6}\pi \rceil = 31$ and $\eta < (16\sqrt{2})^{-1} < 2$.

Applying Lemma 2.3 (with $D_0 \equiv 1$, $\Lambda_0 = 1$) gives $\mathbb{P}_{L,m}(\mathcal{E}_\alpha) \ge (e^{-C_g} c_{SU(3)}(d, r, \eta))^K$ for every cube $B_\alpha$ of side $M = R - 1$. Lemma 2.4(1) yields the finite-volume bound. Since $\mu_{L,m}((0,\infty)) \le q / a^4$ uniformly in $L$ and $m$, and $\lfloor L/(R-1) \rfloor^3 / L^3 \to (R-1)^{-3}$ as $L \to \infty$, Lemma 2.4(2) gives the bound on $\mu_0([\lambda_1, \lambda_2])$. Every open neighborhood of any $\lambda \in (0, 1/a]$ contains a closed interval $[\lambda_1, \lambda_2] \subset (0, 1/a]$, so $(0, 1/a] \subset \operatorname{supp}(\mu_0)$ and $\lambda_g = 0$. $\square$

### 3.1. Wilson and Shamir/Möbius kernels and buffer-free quasimodes

On $\mathcal{H} = \ell^2(\Lambda; \mathbb{C}^4 \otimes \mathbb{C}^3)$, define the dimensionless Wilson–Dirac operator with negative mass $-M_0 = -1$ (Wilson parameter $1$) by
$$
D_W(U) := -I + \frac{1}{2} \sum_{\mu=0}^3 \Bigl( (2I - T_\mu(U) - T_\mu(U)^\dagger) + \gamma_\mu (T_\mu(U) - T_\mu(U)^\dagger) \Bigr) = 3I - \sum_{\mu=0}^3 \bigl( P_\mu^- T_\mu(U) + P_\mu^+ T_\mu(U)^\dagger \bigr),
$$
where $P_\mu^\mp := \frac{1}{2}(I_4 \mp \gamma_\mu)$ are mutually orthogonal rank-$2$ orthogonal projectors satisfying $P_\mu^- + P_\mu^+ = I_4$ and $\gamma_5 P_\mu^- \gamma_5 = P_\mu^+$. Thus $\gamma_5 D_W(U) \gamma_5 = D_W(U)^\dagger$, and $H_W(U) := \gamma_5 D_W(U)$ is Hermitian. Moreover, $2I - T_\mu - T_\mu^\dagger = (T_\mu - I)^\dagger (T_\mu - I) \ge 0$, so for $B_W(U) := 2I + D_W(U)$ we have $\frac{1}{2}(B_W + B_W^\dagger) \ge I$. Hence $\|B_W v\|_2 \|v\|_2 \ge \operatorname{Re}\langle v, B_W v \rangle \ge \|v\|_2^2$, so $B_W(U)$ is invertible with $\|B_W(U)^{-1}\|_{\mathrm{op}} \le 1$ for every $U \in SU(3)^E$.

For $\alpha > 0$, we consider both the scaled Wilson kernel ($\iota = 0$) and the Shamir/Möbius kernel ($\iota = 1$), writing $H(U) = C(U) B(U)^{-1}$ with $C(U) := \alpha \gamma_5 D_W(U)$ and
$$
B(U) := \begin{cases} I, & \iota = 0 \quad (H = \alpha H_W), \\ 2I + D_W(U), & \iota = 1 \quad (H = H_M := \alpha \gamma_5 D_W(U) (2I + D_W(U))^{-1}). \end{cases}
$$
In both cases $\|B(U)^{-1}\|_{\mathrm{op}} \le 1$, and $H(U)$ is Hermitian (for $\iota = 1$, $D_W$ and $B_W$ commute and are $\gamma_5$-Hermitian, so $H_M^\dagger = \alpha (B_W^\dagger)^{-1} D_W^\dagger \gamma_5 = \alpha \gamma_5 B_W^{-1} D_W = H_M$). For an **even** integer $L_s = 2n_s \ge 2$, define the polar sign approximation
$$
s_{L_s}(x) := \frac{(1+x)^{L_s} - (1-x)^{L_s}}{(1+x)^{L_s} + (1-x)^{L_s}}, \qquad x \in \mathbb{R}.
$$
(Evenness of $L_s$ is essential: for odd $L_s$, $|s_{L_s}(x)|$ can exceed $1$, e.g., $s_3(2) = 14/13 > 1$.) Following [9, Eq. (2.1)] and [15, Eqs. (3)–(5)], define the dimensionless 4D effective domain-wall operator (for $\hat m = am \in [0, 1]$) and its massless Hermitian counterpart, as well as the exact Neuberger overlap operator [4] (for $\det D_W(U) \ne 0$):
$$
D_{\mathrm{DW}}(\hat m; U) := \frac{1 + \hat m}{2} I + \frac{1 - \hat m}{2} \gamma_5 s_{L_s}(H(U)), \qquad H_{\mathrm{DW}}(0; U) := \frac{1}{2a}\bigl(\gamma_5 + s_{L_s}(H(U))\bigr),
$$
$$
D_{\mathrm{ov}}(U) := \frac{1}{a}\bigl(I + \gamma_5 \operatorname{sgn}(H(U))\bigr), \qquad H_{\mathrm{ov}}(0; U) := \gamma_5 D_{\mathrm{ov}}(U) = \frac{1}{a}\bigl(\gamma_5 + \operatorname{sgn}(H(U))\bigr).
$$
(Here we set $\operatorname{sgn}(0) := 0$ when extending $\operatorname{sgn}$ to all of $\mathbb{R}$.)

### Lemma 3.2 (Buffer-free quasimode bound for $s_{L_s}(H)$ and $\operatorname{sgn}(H)$)

1. For every even integer $L_s \ge 2$, $s_{L_s}$ is odd, $|s_{L_s}(x)| \le 1$ for all $x \in \mathbb{R}$, $s_{L_s}(x) > 0$ and $|s_{L_s}'(x)| \le 2/x$ for all $x > 0$, and for all $h_0 > 0$ and $x \in \mathbb{R}$,
   $$
   |s_{L_s}(x) - s_{L_s}(\pm h_0)| \le \frac{4}{h_0} |x \mp h_0|, \qquad |\operatorname{sgn}(x) \mp 1| \le \frac{2}{h_0} |x \mp h_0|.
   $$
2. Fix $\iota \in \{0, 1\}$, $\alpha > 0$, even $L_s \ge 2$, and $\theta \in [0, \pi]$. Set
   $$
   (h_0(\theta), c(\theta)) := \begin{cases} (\alpha, \, \cos\theta), & \iota = 0, \\ \bigl(\alpha (5 - 4\cos\theta)^{-1/2}, \, (2\cos\theta - 1)(5 - 4\cos\theta)^{-1/2}\bigr), & \iota = 1, \end{cases}
   $$
   $\sigma(\theta) := s_{L_s}(h_0(\theta))$, $\mu_{\mathrm{DW}}(\theta) := \frac{1}{2}\sqrt{(1 - \sigma(\theta))^2 + 2\sigma(\theta)(1 - c(\theta))}$, and $\lambda_{\mathrm{ov}}(\theta) := \sqrt{2(1 - c(\theta))}$. Let $R \ge 2$, $L \ge R + 1$, $B = \mathbf{x}_0 + \{1, \dots, R-1\}^3$, and $\eta \ge 0$. Whenever $U \in SU(3)^E$ satisfies $\|U_e - U_e^{(0)}\|_{\mathrm{op}} \le \eta$ for all $e \in E_{\mathrm{in}}(B)$ (with target links for $\theta$), there exist unit vectors $\psi_{\mathrm{DW}}, \psi_{\mathrm{ov}} \in \mathcal{H}$ supported on $\mathbb{Z}_{N_t} \times B$ such that
   $$
   \bigl\|\bigl(a H_{\mathrm{DW}}(0; U) - \mu_{\mathrm{DW}}(\theta) I\bigr)\psi_{\mathrm{DW}}\bigr\|_2 \le 4\sqrt{2}\left(\frac{3\pi}{R} + 4\eta\right),
   $$
   $$
   \bigl\|\bigl(a H_{\mathrm{ov}}(0; U) - \lambda_{\mathrm{ov}}(\theta) I\bigr)\psi_{\mathrm{ov}}\bigr\|_2 \le 4\sqrt{2}\left(\frac{3\pi}{R} + 4\eta\right).
   $$
   Moreover, $\mu_{\mathrm{DW}}([0, \pi]) \supset [\mu_{\mathrm{res}}(\alpha, L_s), 1/2]$ where $\mu_{\mathrm{res}}(\alpha, L_s) := \frac{(\alpha - 1)^{L_s}}{(\alpha + 1)^{L_s} + (\alpha - 1)^{L_s}}$, and $\lambda_{\mathrm{ov}}([0, \pi/3]) \supset [0, 1]$.

*Proof.* (1) Since $L_s$ is even, $(1+x)^{L_s} \ge 0$ and $(1-x)^{L_s} \ge 0$ cannot vanish simultaneously, so $|s_{L_s}(x)| \le 1$, $s_{L_s}(-x) = -s_{L_s}(x)$, and for $x > 0$ we have $|1+x| > |1-x|$, hence $s_{L_s}(x) > 0$. Also $s_{L_s}(1/x) = s_{L_s}(x)$ for $x > 0$ (multiplying numerator and denominator by $x^{L_s}$ and using $(x-1)^{L_s} = (1-x)^{L_s}$), so differentiating gives $x |s_{L_s}'(x)| = x^{-1} |s_{L_s}'(x^{-1})|$. It therefore suffices to check $x |s_{L_s}'(x)| \le 2$ for $x \in (0, 1]$. At $x = 1$, $s_{L_s}'(1) = 0$ (as $s_{L_s}'(x) = 4 L_s (1-x^2)^{L_s-1} / ((1+x)^{L_s} + (1-x)^{L_s})^2$). For $x \in (0, 1)$, put $u := (1-x)/(1+x) \in (0, 1)$; then $1 - u = 2x/(1+x)$, $u' = -2/(1+x)^2$, and $s_{L_s}(x) = (1 - u^{L_s})/(1 + u^{L_s})$, so
$$
0 < x s_{L_s}'(x) = \frac{4 L_s x u^{L_s - 1}}{(1+x)^2 (1 + u^{L_s})^2} = \frac{2 L_s (1 - u) u^{L_s - 1}}{(1+x)(1 + u^{L_s})^2} \le 2 L_s (1 - u) u^{L_s - 1} \le 2 (1 - u) \sum_{k=0}^{L_s - 1} u^k = 2(1 - u^{L_s}) < 2.
$$
Now let $h_0 > 0$. If $x \ge h_0/2$, the mean value theorem yields $|s_{L_s}(x) - s_{L_s}(h_0)| \le \sup_{\xi \ge h_0/2} |s_{L_s}'(\xi)| \cdot |x - h_0| \le \frac{4}{h_0}|x - h_0|$. If $x < h_0/2$, then $|x - h_0| > h_0/2$ and $|s_{L_s}(x) - s_{L_s}(h_0)| \le 2 < \frac{4}{h_0}|x - h_0|$. Oddness gives the $-h_0$ case. For $\operatorname{sgn}$, if $x > 0$ then $|\operatorname{sgn}(x) - 1| = 0$; if $x \le 0$ then $|x - h_0| \ge h_0$ and $|\operatorname{sgn}(x) - 1| \le 2 \le \frac{2}{h_0}|x - h_0|$; oddness gives the $-h_0$ case.

(2) Define the $4 \times 4$ spin matrix $D_W(p) := -\cos\theta \, I_4 + i \sin\theta \, \gamma_0$. Note that for any $v \in \mathcal{H}$ and any $U, U^{(0)}$ obeying $\|U_e - U_e^{(0)}\|_{\mathrm{op}} \le \eta$ on all links incident to $\operatorname{supp} v$, because $P_\mu^-$ and $P_\mu^+$ are mutually orthogonal and commute with $\Delta T_\mu := T_\mu(U) - T_\mu(U^{(0)})$ and $\Delta T_\mu^\dagger$,
$$
\|P_\mu^- \Delta T_\mu v + P_\mu^+ \Delta T_\mu^\dagger v\|_2^2 = \|\Delta T_\mu P_\mu^- v\|_2^2 + \|\Delta T_\mu^\dagger P_\mu^+ v\|_2^2 \le \eta^2 \bigl(\|P_\mu^- v\|_2^2 + \|P_\mu^+ v\|_2^2\bigr) = \eta^2 \|v\|_2^2,
$$
so $\|(D_W(U) - D_W(U^{(0)}))v\|_2 \le 4\eta \|v\|_2$. For any spinor $\xi \in \mathbb{C}^4$, set $v_\xi := \xi \otimes \psi_0$. Taking $U^{(0)}$ equal to the target links on $E_{\mathrm{in}}(B)$ and $I_3$ elsewhere, the temporal piece $(-I + I - P_0^- T_0(U^{(0)}) - P_0^+ T_0(U^{(0)})^\dagger) v_\xi = (D_W(p)\xi) \otimes \psi_0$, while for each $j \in \{1, 2, 3\}$,
$$
\|(I - P_j^- T_j(U^{(0)}) - P_j^+ T_j(U^{(0)})^\dagger) v_\xi\|_2^2 = \|P_j^- \xi\|_2^2 \|(I - T_j^0)f\|_2^2 + \|P_j^+ \xi\|_2^2 \|(I - (T_j^0)^\dagger)f\|_2^2 = 4\sin^2\!\left(\frac{\pi}{2R}\right) \|\xi\|_2^2 < \frac{\pi^2}{R^2} \|\xi\|_2^2,
$$
where $T_j^0$ is the free forward shift. Summing over $j = 1, 2, 3$ and adding the perturbation gives
$$
\|(D_W(U) - D_W(p)) v_\xi\|_2 \le \left(\frac{3\pi}{R} + 4\eta\right) \|\xi\|_2.
$$

Set $\Gamma_0 := i \gamma_5 \gamma_0$; then $\Gamma_0^\dagger = \Gamma_0$, $\Gamma_0^2 = I_4$, $\operatorname{Tr}\Gamma_0 = 0$, and $\{\gamma_5, \Gamma_0\} = 0$. For $\iota = 0$, $H(p) := \alpha \gamma_5 D_W(p) = \alpha(-\cos\theta \, \gamma_5 + \sin\theta \, \Gamma_0) = h_0(\theta)(-c(\theta)\gamma_5 + s(\theta)\Gamma_0)$ with $s(\theta) = \sin\theta$. For $\iota = 1$, $B(p) := 2I_4 + D_W(p)$ satisfies $B(p)^\dagger B(p) = ((2 - \cos\theta)^2 + \sin^2\theta) I_4 = (5 - 4\cos\theta) I_4$, so $\|B(p)^{-1}\|_{\mathrm{op}} = (5 - 4\cos\theta)^{-1/2}$, and
$$
H(p) := \alpha \gamma_5 D_W(p) B(p)^{-1} = \frac{\alpha}{5 - 4\cos\theta}\bigl((1 - 2\cos\theta)\gamma_5 + 2\sin\theta \, \Gamma_0\bigr) = h_0(\theta)\bigl(-c(\theta)\gamma_5 + s(\theta)\Gamma_0\bigr)
$$
with $s(\theta) = 2\sin\theta / \sqrt{5 - 4\cos\theta}$ and $c(\theta)^2 + s(\theta)^2 = 1$. In both cases $H(p)$ is Hermitian with $H(p)^2 = h_0(\theta)^2 I_4$. Moreover, for any unit spinor $\xi$:
- if $\iota = 0$, $\|(H(U) - H(p))v_\xi\|_2 = \alpha \|(D_W(U) - D_W(p))v_\xi\|_2 \le h_0(\theta)(3\pi/R + 4\eta)$;
- if $\iota = 1$, using $D_W B_W^{-1} = I - 2 B_W^{-1}$, we have $D_W(U) B_W(U)^{-1} - D_W(p) B(p)^{-1} = 2 B_W(U)^{-1}(D_W(U) - D_W(p)) B(p)^{-1}$, so $\|B_W(U)^{-1}\|_{\mathrm{op}} \le 1$ and $(B(p)^{-1}) v_\xi = v_{B(p)^{-1}\xi}$ yield
  $$
  \|(H(U) - H(p))v_\xi\|_2 \le 2\alpha \left(\frac{3\pi}{R} + 4\eta\right) \|B(p)^{-1}\xi\|_2 = 2 h_0(\theta) \left(\frac{3\pi}{R} + 4\eta\right).
  $$

For any $\tilde\sigma \in [0, 1]$, the Hermitian $4 \times 4$ matrix $M_{\tilde\sigma} := \gamma_5 + \tilde\sigma h_0(\theta)^{-1} H(p) = (1 - \tilde\sigma c(\theta))\gamma_5 + \tilde\sigma s(\theta)\Gamma_0$ is traceless and satisfies $M_{\tilde\sigma}^2 = ((1 - \tilde\sigma c)^2 + \tilde\sigma^2 s^2) I_4 = ((1 - \tilde\sigma)^2 + 2\tilde\sigma(1 - c)) I_4$. Thus $\frac{1}{2} M_{\sigma(\theta)}$ has a unit eigenvector $\chi_{\mathrm{DW}}$ with eigenvalue $+\mu_{\mathrm{DW}}(\theta)$, and $M_1$ has a unit eigenvector $\chi_{\mathrm{ov}}$ with eigenvalue $+\lambda_{\mathrm{ov}}(\theta)$. Decompose $\chi_{\mathrm{DW}} = c_+ \chi_+ + c_- \chi_-$ into orthonormal eigenvectors of $H(p)$ with $H(p)\chi_\pm = \pm h_0(\theta)\chi_\pm$ (so $|c_+|^2 + |c_-|^2 = 1$ and $|c_+| + |c_-| \le \sqrt{2}$), and set $\psi_{\mathrm{DW}} := v_{\chi_{\mathrm{DW}}} = c_+ v_{\chi_+} + c_- v_{\chi_-}$. Since $s_{L_s}(H(p))\chi_\pm = s_{L_s}(\pm h_0)\chi_\pm$, applying part (1) via the spectral theorem for the Hermitian operator $H(U)$ gives
$$
\begin{aligned}
\bigl\|\bigl(a H_{\mathrm{DW}}(0; U) - \mu_{\mathrm{DW}}(\theta) I\bigr)\psi_{\mathrm{DW}}\bigr\|_2
&= \frac{1}{2} \bigl\|\bigl(s_{L_s}(H(U)) - s_{L_s}(H(p))\bigr)\psi_{\mathrm{DW}}\bigr\|_2 \\
&\le \frac{1}{2} \sum_{\pm} |c_\pm| \frac{4}{h_0(\theta)} \|(H(U) \mp h_0(\theta) I) v_{\chi_\pm}\|_2 \\
&\le \frac{1}{2} (|c_+| + |c_-|) \cdot 8 \left(\frac{3\pi}{R} + 4\eta\right) \le 4\sqrt{2}\left(\frac{3\pi}{R} + 4\eta\right).
\end{aligned}
$$
The identical calculation for $\psi_{\mathrm{ov}} := v_{\chi_{\mathrm{ov}}}$, replacing $\frac{1}{2} \cdot \frac{4}{h_0}$ by $1 \cdot \frac{2}{h_0}$, gives the same bound $4\sqrt{2}(3\pi/R + 4\eta)$.

Finally, $\mu_{\mathrm{DW}}$ and $\lambda_{\mathrm{ov}}$ are continuous on $[0, \pi]$. At $\theta = 0$, $h_0(0) = \alpha$ and $c(0) = 1$, so $\mu_{\mathrm{DW}}(0) = \frac{1}{2}(1 - s_{L_s}(\alpha)) = \mu_{\mathrm{res}}(\alpha, L_s) < 1/2$ and $\lambda_{\mathrm{ov}}(0) = 0$. At $\theta = \pi$, $c(\pi) = -1$ and $\sigma(\pi) > 0$, so $\mu_{\mathrm{DW}}(\pi) = \frac{1}{2}(1 + \sigma(\pi)) > 1/2$. At $\theta = \pi/3$, $c(\pi/3) = 1/2$ ($\iota = 0$, $\lambda_{\mathrm{ov}}(\pi/3) = 1$) or $c(\pi/3) = 0$ ($\iota = 1$, $\lambda_{\mathrm{ov}}(\pi/3) = \sqrt{2} > 1$). The intermediate value theorem gives both range inclusions. $\square$

### Lemma 3.3 (5D block-cyclic determinant and Pauli–Villars single-link ratio)

Fix $\iota \in \{0, 1\}$, $\alpha > 0$, even $L_s = 2n_s \ge 2$, and $N_t, L \ge 2$. Write $H = C B^{-1}$, $A_\pm := B \pm C$, $P_\pm := \frac{1}{2}(I \pm \gamma_5)$, $L_{\hat m} := P_+ + \hat m P_-$, and $R_{\hat m} := \hat m P_+ + P_-$. Define the $L_s \times L_s$ block matrix $\mathcal{M}(\hat m; U)$ on $\mathcal{H}^{L_s}$ (block indices $0, \dots, L_s - 1$) whose nonzero blocks are: $\mathcal{M}_{j,j} = A_+$ for $0 \le j \le L_s - 2$; $\mathcal{M}_{0, L_s - 1} = A_-$; $\mathcal{M}_{j, j-1} = -A_-$ for $1 \le j \le L_s - 2$; $\mathcal{M}_{L_s - 1, L_s - 2} = -R_{\hat m} A_-$; and $\mathcal{M}_{L_s - 1, L_s - 1} = L_{\hat m} A_+$. Then for all $U \in SU(3)^E$ and $\hat m \in (0, 1]$:
1. $\det D_{\mathrm{DW}}(\hat m; U) > 0$, $\det \mathcal{M}(1; U) > 0$, and $\det D_{\mathrm{DW}}(\hat m; U) = \det \mathcal{M}(\hat m; U) / \det \mathcal{M}(1; U)$.
2. For each link $e \in E$ with all other links fixed, $U_e \mapsto \det \mathcal{M}(\hat m; U)$ is a polynomial of total degree at most $24 L_s$ in $(U_{e,ab}, \overline{U_{e,ab}})$.
3. Whenever $U, U' \in SU(3)^E$ differ on at most one link,
   $$
   \frac{\det \mathcal{M}(1; U')}{\det \mathcal{M}(1; U)} \le \Lambda_{\mathrm{PV}}(L_s, \alpha) := \prod_{k=1}^{n_s} \left(1 + 2\sqrt{\iota + \alpha^2 \omega_k^2}\right)^{24}, \qquad \omega_k := \cot\!\left(\frac{(2k-1)\pi}{2 L_s}\right).
   $$

*Proof.* (1) Since $\|s_{L_s}(H)\|_{\mathrm{op}} \le 1$, for every unit $v \in \mathcal{H}$ we have $\operatorname{Re}\langle v, D_{\mathrm{DW}}(\hat m) v \rangle \ge \frac{1+\hat m}{2} - \frac{1-\hat m}{2} = \hat m > 0$, so $\det D_{\mathrm{DW}}(\hat m; U) \ne 0$ for all $\hat m \in (0, 1]$. Since $\gamma_5 D_{\mathrm{DW}}(\hat m) \gamma_5 = D_{\mathrm{DW}}(\hat m)^\dagger$, $\det D_{\mathrm{DW}}(\hat m; U) \in \mathbb{R}$; by continuity from $\hat m = 1$ (where $D_{\mathrm{DW}}(1) = I$), $\det D_{\mathrm{DW}}(\hat m; U) > 0$.

Set $X := I + H$ and $Y := I - H$, so $A_+ = X B$, $A_- = Y B$, and $X Y = Y X$. Right-multiplying $\mathcal{M}(\hat m; U)$ by $\operatorname{diag}(B^{-1}, \dots, B^{-1})$ gives $\det \mathcal{M}(\hat m; U) = (\det B)^{L_s} \det \widetilde{\mathcal{M}}(\hat m)$, where $\widetilde{\mathcal{M}}(\hat m)$ has $X, Y$ in place of $A_+, A_-$. Suppose first that $X$ is invertible. Performing unit-determinant block row operations—adding $Y X^{-1}$ times row $j - 1$ to row $j$ for $j = 1, \dots, L_s - 2$, and then adding $R_{\hat m} Y X^{-1}$ times row $L_s - 2$ to row $L_s - 1$—produces an upper block-triangular matrix with diagonal blocks $X, \dots, X$ ($L_s - 1$ times) and bottom-right block $L_{\hat m} X + R_{\hat m} (Y X^{-1})^{L_s - 1} Y = (L_{\hat m} X^{L_s} + R_{\hat m} Y^{L_s}) X^{-(L_s - 1)}$ (using $XY = YX$). Hence $\det \widetilde{\mathcal{M}}(\hat m) = \det(L_{\hat m} X^{L_s} + R_{\hat m} Y^{L_s})$. For general $H$ (even when $-1 \in \sigma(H)$), replacing $H$ by $t H$ makes both sides polynomials in $t \in \mathbb{C}$ that agree for all $|t| < (\|H\|_{\mathrm{op}} + 1)^{-1}$, hence at $t = 1$.

Now write $Q_{L_s}(x) := (1+x)^{L_s} + (1-x)^{L_s}$ and $P_{L_s}(x) := (1+x)^{L_s} - (1-x)^{L_s}$. Since $L_{\hat m} = \frac{1+\hat m}{2} I + \frac{1-\hat m}{2}\gamma_5$ and $R_{\hat m} = \frac{1+\hat m}{2} I - \frac{1-\hat m}{2}\gamma_5$, we have $L_{\hat m} X^{L_s} + R_{\hat m} Y^{L_s} = D_{\mathrm{DW}}(\hat m) Q_{L_s}(H)$, so $\det \mathcal{M}(\hat m; U) = (\det B)^{L_s} \det D_{\mathrm{DW}}(\hat m; U) \det Q_{L_s}(H)$. At $\hat m = 1$, $\det \mathcal{M}(1; U) = (\det B)^{L_s} \det Q_{L_s}(H)$. Since $H$ is Hermitian and $Q_{L_s}(x) \ge 2$ on $\mathbb{R}$, $\det Q_{L_s}(H) > 0$; since $\gamma_5 B \gamma_5 = B^\dagger$ and $B$ is invertible, $\det B \in \mathbb{R} \setminus \{0\}$, so $(\det B)^{L_s} > 0$ because $L_s$ is even. Dividing yields $\det D_{\mathrm{DW}}(\hat m; U) = \det \mathcal{M}(\hat m; U) / \det \mathcal{M}(1; U)$.

(2) Because $L_{\hat m}$, $R_{\hat m}$, and $\gamma_5$ are site-diagonal and $N_t, L \ge 2$, in each of the $L_s$ block rows of $\mathcal{M}(\hat m; U)$ a single link $e = (x, \mu)$ enters linearly only in the $12$ rows of site $x$ (via $U_e$) and the $12$ rows of site $x + \hat\mu$ (via $U_e^\dagger$). Thus at most $24 L_s$ rows depend on $U_e$, each with entries of degree at most $1$ in $(U_{e,ab}, \overline{U_{e,ab}})$, so $\det \mathcal{M}(\hat m; U)$ has total degree at most $24 L_s$.

(3) The polynomial $Q_{L_s}(x)$ has degree $2n_s$, satisfies $Q_{L_s}(0) = 2$, and vanishes at $x = i \tan\frac{(2k-1)\pi}{2L_s} = i / \omega_k$ and $-i / \omega_k$ for $k = 1, \dots, n_s$ (since $(1 + i\tan\varphi)/(1 - i\tan\varphi) = e^{2i\varphi} = e^{i(2k-1)\pi/L_s}$, whose $L_s$-th power is $-1$). Hence $Q_{L_s}(x) = 2 \prod_{k=1}^{n_s} (1 + i\omega_k x)(1 - i\omega_k x)$, and
$$
\det \mathcal{M}(1; U) = 2^{\dim\mathcal{H}} \prod_{k=1}^{n_s} \det M_{k,+}(U) \det M_{k,-}(U), \qquad M_{k,\pm}(U) := B(U) \pm i\omega_k C(U) = (I \pm i\omega_k H(U)) B(U).
$$
Since $H(U)$ is Hermitian and $\omega_k \in \mathbb{R}$, $\|(I \pm i\omega_k H(U))^{-1}\|_{\mathrm{op}} \le 1$, so $\|M_{k,\pm}(U)^{-1}\|_{\mathrm{op}} \le \|B(U)^{-1}\|_{\mathrm{op}} \le 1$. If $U'$ differs from $U$ only at $e = (x, \mu)$ (with $x \ne x + \hat\mu$), then $\Delta D_W := D_W(U') - D_W(U)$ consists of $-s_\mu(x) P_\mu^- (U_e' - U_e)$ from site $x + \hat\mu$ to site $x$ and $-s_\mu(x) P_\mu^+ (U_e' - U_e)^\dagger$ from site $x$ to site $x + \hat\mu$. Because $\operatorname{rank} P_\mu^\mp = 2$ and there are $3$ colors, each block has rank at most $6$, so $\operatorname{rank}(\Delta D_W) \le 12$; because the two blocks have orthogonal domains and orthogonal ranges, $\|\Delta D_W\|_{\mathrm{op}} \le \|U_e' - U_e\|_{\mathrm{op}} \le 2$. Writing $\Delta M_{k,\pm} = (\iota I \pm i\alpha \omega_k \gamma_5) \Delta D_W$ and noting $\|\iota I \pm i\alpha \omega_k \gamma_5\|_{\mathrm{op}} = \sqrt{\iota + \alpha^2 \omega_k^2}$ (since $\gamma_5^\dagger = \gamma_5$, $\gamma_5^2 = I$, $\iota^2 = \iota$), the matrix $E_{k,\pm} := M_{k,\pm}(U)^{-1} \Delta M_{k,\pm}$ satisfies $\operatorname{rank}(E_{k,\pm}) \le 12$ and $\|E_{k,\pm}\|_{\mathrm{op}} \le 2\sqrt{\iota + \alpha^2 \omega_k^2}$. Hence $I + E_{k,\pm}$ has at most $12$ eigenvalues (counting algebraic multiplicity) distinct from $1$, each of modulus at most $1 + \|E_{k,\pm}\|_{\mathrm{op}}$, so $|\det(I + E_{k,\pm})| \le (1 + 2\sqrt{\iota + \alpha^2 \omega_k^2})^{12}$. Multiplying over both signs $\pm$ and $k = 1, \dots, n_s$ gives (3). $\square$

### Theorem 3.4 (Finite-spacing no-gap theorem for finite-$L_s$ DWF and exact overlap valence)

Fix $a > 0$, $N_t \ge 2$, and a measurable gauge action $S_g$ on $SU(3)^E$ with single-link oscillation at most $C_g < \infty$ (uniformly in $L$).

**(a) Unrooted finite-$L_s$ domain-wall / polar-overlap fermions (sea and valence).** Fix $\iota \in \{0, 1\}$, $\alpha > 0$, even $L_s = 2n_s \ge 2$, and $r \ge 0$ (in particular, $r = 2$ gives $N_f = 2$ degenerate unrooted, doubler-free dynamical quarks). For $m \in (0, 1/a)$, let $d\mathbb{P}_{L,m}(U) \propto e^{-S_g(U)} [\det D_{\mathrm{DW}}(am; U)]^r \, d\mu_E(U)$, and let $\mu_{L,m}^{\mathrm{DW}}$ be the averaged positive spectral measure of $H_{\mathrm{DW}}(0; U)$ per unit four-volume. For every $0 < \lambda_1 < \lambda_2 \le 1/(2a)$ whose midpoint satisfies $a(\lambda_1 + \lambda_2)/2 \ge \mu_{\mathrm{res}}(\alpha, L_s) = \frac{(\alpha - 1)^{L_s}}{(\alpha + 1)^{L_s} + (\alpha - 1)^{L_s}}$, set $\hat\rho := a(\lambda_2 - \lambda_1)/2$, $R := \lceil 48\pi / \hat\rho \rceil$, $\eta := \hat\rho / 64$, and $K := N_t (R-1)^2 (4R-1)$. Then every vague limit point $\mu_0^{\mathrm{DW}}$ (taking $L \to \infty$ first, then $m \to 0^+$) satisfies
$$
\mu_0^{\mathrm{DW}}([\lambda_1, \lambda_2]) \ge \frac{1}{2 a^4 N_t (R-1)^3} \left( e^{-C_g} \Lambda_{\mathrm{PV}}(L_s, \alpha)^{-r} c_{SU(3)}(24 L_s, r, \eta) \right)^K > 0.
$$
In particular, for $\alpha = 1$ (Shamir DWF for $\iota = 1$, polar-Wilson for $\iota = 0$), $\mu_{\mathrm{res}}(1, L_s) = 0$, so $(0, 1/(2a)] \subset \operatorname{supp}(\mu_0^{\mathrm{DW}})$ and $\lambda_g = 0$ for every even $L_s \ge 2$. For $\alpha \ne 1$, $[\mu_{\mathrm{res}}(\alpha, L_s)/a, 1/(2a)] \subset \operatorname{supp}(\mu_0^{\mathrm{DW}})$, so $\lambda_g \le \mu_{\mathrm{res}}(\alpha, L_s)/a$ (e.g., $\mu_{\mathrm{res}}(2, 12) = 1/531{,}442$ and $\mu_{\mathrm{res}}(2, 16) = 1/43{,}046{,}722$). In the $2\times$-rescaled convention $2 H_{\mathrm{DW}}(0; U) = \frac{1}{a}(\gamma_5 + s_{L_s}(H))$, all spectral endpoints and $\mu_{\mathrm{res}}$ double.

**(b) Exact Ginsparg–Wilson overlap valence operator (mixed action).** Let $\mathbb{P}_{L,m}$ be any of the sea ensembles from Theorem 3.1 (quenched $r = 0$, staggered with even $N_t, L$ and $d = 6$, or naive with $d = 24$, all with $\Lambda_0 = 1$) or from part (a) ($d = 24 L_s$, $\Lambda_0 = \Lambda_{\mathrm{PV}}(L_s, \alpha)^r$). Fix a valence kernel $\iota_{\mathrm{val}} \in \{0, 1\}$ (with $\alpha_{\mathrm{val}} > 0$). Then $\det D_W(U) \ne 0$ (hence $D_{\mathrm{ov}}(U)$ is well defined and satisfies the exact Ginsparg–Wilson relation $\gamma_5 D_{\mathrm{ov}} + D_{\mathrm{ov}} \gamma_5 = a D_{\mathrm{ov}} \gamma_5 D_{\mathrm{ov}}$) for $\mathbb{P}_{L,m}$-a.e. $U$. Let $\mu_{L,m}^{\mathrm{ov}}$ count, per unit four-volume, the complex-conjugate eigenvalue pairs $(z, \bar z)$ of $D_{\mathrm{ov}}(U)$ with $\operatorname{Im} z > 0$ labeled by $\lambda = |z| \in (0, 2/a)$ (excluding exact zero modes $z = 0$ and real doubler modes $z = 2/a$). For every $0 < \lambda_1 < \lambda_2 \le 1/a$, with $\hat\rho := a(\lambda_2 - \lambda_1)/2$, $R := \lceil 48\pi / \hat\rho \rceil$, $\eta := \hat\rho / 64$, and $K := N_t (R-1)^2 (4R-1)$, every vague limit point $\mu_0^{\mathrm{ov}}$ ($L \to \infty$ first, then $m \to 0^+$) satisfies
$$
\mu_0^{\mathrm{ov}}([\lambda_1, \lambda_2]) \ge \frac{1}{2 a^4 N_t (R-1)^3} \left( e^{-C_g} \Lambda_0^{-1} c_{SU(3)}(d, r, \eta) \right)^K > 0.
$$
Thus $(0, 1/a] \subset \operatorname{supp}(\mu_0^{\mathrm{ov}})$ and $\lambda_g = 0$. The same lower bound holds for the stereographically projected eigenvalue $\tilde\lambda = \lambda / \sqrt{1 - a^2 \lambda^2 / 4}$ on $[\tilde\lambda_1, \tilde\lambda_2]$ (so $(0, \frac{2}{\sqrt{3}a}] \subset \operatorname{supp}(\tilde\mu_0^{\mathrm{ov}})$) and for $\operatorname{Im} z = \lambda \sqrt{1 - a^2 \lambda^2 / 4}$ on $[\lambda_1\sqrt{1 - a^2\lambda_1^2/4}, \lambda_2\sqrt{1 - a^2\lambda_2^2/4}]$ (so $(0, \frac{\sqrt{3}}{2a}] \subset \operatorname{supp}(\mu_0^{\mathrm{Im}})$), whether $\mu_{L,m}^{\mathrm{Im}}$ counts all complex-conjugate pairs with $\operatorname{Im} z > 0$ or restricts to the branch $a\lambda \le \sqrt{2}$.

*Proof.* (a) By Lemma 3.3, $[\det D_{\mathrm{DW}}(am; U)]^r = |\det \mathcal{M}(am; U)|^r / D_0(U)$ where $D_0(U) := [\det \mathcal{M}(1; U)]^r > 0$ has single-link ratio at most $\Lambda_{\mathrm{PV}}(L_s, \alpha)^r$, and $\det \mathcal{M}(am; U)$ has single-link degree at most $24 L_s$. Since $\hat\lambda_0 := a(\lambda_1 + \lambda_2)/2 \in [\mu_{\mathrm{res}}(\alpha, L_s), 1/2)$, Lemma 3.2(2) provides $\theta \in [0, \pi]$ with $\mu_{\mathrm{DW}}(\theta) = \hat\lambda_0$. With $R = \lceil 48\pi / \hat\rho \rceil$ and $\eta = \hat\rho / 64 < 2$, we have $4\sqrt{2}(3\pi/R + 4\eta) \le 4\sqrt{2}(\hat\rho/16 + \hat\rho/16) = \hat\rho / \sqrt{2}$. Combining Lemmas 2.3, 3.2(2), and 2.4 (for $L \ge R + 1$, with $\mu_{L,m}^{\mathrm{DW}}((0,\infty)) \le 12/a^4$) yields the bound.

(b) At the trivial configuration $U \equiv I_3$, every plaquette is $I_3$, so $H_W(I_3)^2 \ge I$ (proved directly in Lemma 4.1(1) below, or by Fourier transform) and $\det D_W(I_3) \ne 0$. Although $I_3 \notin \Phi(\Theta)$ (since $\theta_j \in (0, \pi/2)$), $\Phi(\Theta)$ is dense in $SU(3)$ (in particular, $\Phi(\mathcal{Q}_\delta \times (-\pi,\pi)^2) \subset B_{6\delta}(I_3)$ for every $\delta \in (0, 1/3]$), so by continuity of $\det D_W$ and $\det D_W(I_3) \ne 0$, in the $8|E|$-angle chart $\Theta^{|E|}$ of Lemma 2.2 the pullback of $\det D_W$ is a not-identically-zero continuous function that is a trigonometric polynomial of degree at most $24$ in each angle; by induction on the number of angles and Fubini's theorem (a nonzero trigonometric polynomial of degree $\le 24$ has at most $48$ roots in $(-\pi, \pi]$), $\{\det D_W = 0\}$ has $\mu_E$-measure zero, hence $\mathbb{P}_{L,m}$-measure zero (since $\mathbb{P}_{L,m} \ll \mu_E$). Since $B_W(U)$ is always invertible, $\det H(U) \ne 0$ whenever $\det D_W(U) \ne 0$, so $S := \operatorname{sgn}(H(U))$ is Hermitian with $S^2 = I$. Setting $V := \gamma_5 S$ (unitary, $\gamma_5 V \gamma_5 = V^\dagger$), $a D_{\mathrm{ov}} = I + V$ is normal, $\gamma_5$-Hermitian, and obeys $\gamma_5 D_{\mathrm{ov}} + D_{\mathrm{ov}} \gamma_5 = a D_{\mathrm{ov}} \gamma_5 D_{\mathrm{ov}}$. Its eigenvalues lie on the circle $|a z - 1| = 1$: real modes at $z = 0$ and $z = 2/a$ give eigenvalues $0$ and $\pm 2/a$ of $H_{\mathrm{ov}}(0; U) = \gamma_5 D_{\mathrm{ov}}(U)$ (since $H_{\mathrm{ov}}^2 = D_{\mathrm{ov}}^\dagger D_{\mathrm{ov}}$), while each nonreal eigenvalue $z = \frac{1}{a}(1 - e^{-i\varphi})$ ($\varphi \in (0, \pi)$) with unit eigenvector $u$ pairs with the orthogonal eigenvector $\gamma_5 u$ of eigenvalue $\bar z$ (since $D_{\mathrm{ov}} \gamma_5 u = \gamma_5 D_{\mathrm{ov}}^\dagger u = \bar z \gamma_5 u$ and $\bar z \ne z$). On $\operatorname{span}\{u, \gamma_5 u\}$, $H_{\mathrm{ov}}$ has matrix $\begin{pmatrix} 0 & \bar z \\ z & 0 \end{pmatrix}$, whose eigenvalues are precisely $+|z|$ and $-|z|$. Thus for any $[\lambda_1, \lambda_2] \subset (0, 1/a] \subset (0, 2/a)$, $\mu_{L,m}^{\mathrm{ov}}([\lambda_1, \lambda_2]) = V_4^{-1} \mathbb{E}_{L,m}[\operatorname{Tr} \mathbf{1}_{[\lambda_1, \lambda_2]}(H_{\mathrm{ov}}(0; U))]$. (Note that with $\operatorname{sgn}(0) = 0$, $\operatorname{sgn}(H(U)) = \lim_{n \to \infty} s_{2n}(H(U))$ pointwise as a limit of continuous functions on $SU(3)^E$, so $H_{\mathrm{ov}}(0; U)$ is Borel measurable on all of $SU(3)^E$.) Choosing $\theta \in (0, \pi/3)$ with $\lambda_{\mathrm{ov}}(\theta) = \hat\lambda_0 \in (0, 1)$ by Lemma 3.2(2) and applying Lemmas 2.3 and 2.4 gives the bound on $\mu_0^{\mathrm{ov}}$. Finally, $\lambda \mapsto \lambda / \sqrt{1 - a^2\lambda^2/4}$ is strictly increasing on all of $(0, 2/a)$, transferring the exact same count to $[\tilde\lambda_1, \tilde\lambda_2]$; meanwhile, $\lambda \mapsto \lambda \sqrt{1 - a^2\lambda^2/4}$ has derivative $(1 - a^2\lambda^2/2)/\sqrt{1 - a^2\lambda^2/4} > 0$ on $(0, \sqrt{2}/a)$ and is strictly increasing on $(0, \sqrt{2}/a]$ (though two-to-one on $(0, 2/a) \setminus \{\sqrt{2}/a\}$, since $\lambda' = \sqrt{4/a^2 - \lambda^2}$ gives the same $\operatorname{Im} z$), so it transfers the exact same count when restricted to $a\lambda \le \sqrt{2}$ and at least the same count when all $\operatorname{Im} z > 0$ pairs are counted, preserving the lower bound before taking limits. $\square$

**Remark 3.5 (Scaling, $a \to 0$ and $L_s \to \infty$ non-uniformity, and certified benchmarks).** At fixed physical $T = (a N_t)^{-1}$ and $\varepsilon > 0$, taking $[\lambda_1, \lambda_2] = [\varepsilon/4, 3\varepsilon/4]$ gives $R \asymp (a\varepsilon)^{-1}$, $K \asymp N_t R^3 \asymp (a^4 T \varepsilon^3)^{-1}$, and $-\ln c_{SU(3)}(d, r, \eta) \asymp (1 + dr)\ln(1/(a\varepsilon))$, so the lower bounds in Theorems 3.1 and 3.4 decay as $\exp(-O((a^4 T \varepsilon^3)^{-1} \ln(1/(a\varepsilon))))$ as $a \to 0$ (and in Theorem 3.4(a), also as $\exp(-O(K L_s \ln(L_s / (a\varepsilon))))$ as $L_s \to \infty$, since $d = 24 L_s$ and $\omega_1 \sim 2 L_s / \pi$). For $N_t = 8$, Wilson $\beta_g = 6$ ($C_g = 54$), and $[\varepsilon/4, 3\varepsilon/4]$, `verify.py` certifies:
- Theorem 3.1 (rooted staggered, $r = 1/2$, $d = 6$): at $a\varepsilon = 1/2$, $R = 124$, $K = 59{,}910{,}840$, $\ln(a^4 \mathrm{lb}) = [-2.9958518 \times 10^{10} \pm 10.1]$; at $a\varepsilon = 1/4$, $R = 247$, $K = 477{,}834{,}336$, $\ln(a^4 \mathrm{lb}) = [-2.5450872 \times 10^{11} \pm 4.27 \times 10^3]$.
- Theorem 3.4(a) (Shamir DWF, $\iota = 1$, $\alpha = 1$, $L_s = 2$, $r = 2$, $d = 48$): at $a\varepsilon = 1/2$, $R = 1207$, $K = 56{,}164{,}500{,}576$, $\ln(a^4 \mathrm{lb}) = [-7.6007363 \times 10^{14} \pm 3.97 \times 10^6]$.

Note also that for $\alpha = 1$, Theorem 3.4(a) requires $L_s$ finite (so the exact Ginsparg–Wilson relation is violated by $O(1 - s_{L_s}(H)^2)$ [9, Eq. (2.5)]), and for $\alpha = 2$ (as in [15]) the bound leaves $(0, \mu_{\mathrm{res}}(2, L_s)/a)$ unconstrained and does not cover stout-smeared links (for which $U_e \mapsto \det D$ is real-analytic rather than polynomial).

---

## 4. Conditional No-Gap Bounds for Exact $N_f = 2$ Neuberger Overlap QCD

For the exact ($L_s = \infty$) Neuberger overlap operator $D_{\mathrm{ov}}(U) = \frac{1}{a}(I + \gamma_5 \operatorname{sgn}(H_W(U)))$ with Wilson kernel $H_W = \gamma_5 D_W$ ($M_0 = 1$), $\det D_{\mathrm{ov}}(m; U)$ is no longer a polynomial in the links, so Lemma 2.2 does not apply directly. Instead, on the Lüscher-admissible domain
$$
\mathcal{A}_{\epsilon_1} := \left\{ U \in SU(3)^E : \max_{p} \|I_3 - U_p\|_{\mathrm{op}} \le \epsilon_1 \right\}, \qquad \epsilon_1 \in (0, 1/40],
$$
we replace polynomiality by **holomorphicity** in a complex strip around an explicit axial-gauge deformation path, controlled via a Combes–Thomas Hilbert–Schmidt estimate and Hadamard's three-circles theorem. For $m \in (0, 1/a]$ ($\hat m := am \in (0, 1]$), write the dimensionless massive overlap operator as $\hat D_{\mathrm{ov}}(\hat m; U) := (1 - \frac{\hat m}{2})(I + \gamma_5 S(U)) + \hat m I$, where $S(U) = \operatorname{sgn}(H_W(U))$.

To complexify, for any $U \in GL(3, \mathbb{C})^E$ define $(T_\mu(U)\psi)(x) := s_\mu(x) U_\mu(x) \psi(x + \hat\mu)$ and $(\widetilde T_\mu(U)\psi)(x) := s_\mu(x - \hat\mu) U_\mu(x - \hat\mu)^{-1} \psi(x - \hat\mu)$, and set $H_W(U) := \gamma_5 \bigl(3I - \sum_{\mu=0}^3 (P_\mu^- T_\mu(U) + P_\mu^+ \widetilde T_\mu(U))\bigr)$. This agrees with the Hermitian $H_W(U)$ on $SU(3)^E$ and depends holomorphically on any holomorphic family $z \mapsto U(z) \in GL(3, \mathbb{C})^E$.

### Lemma 4.1 (Kernel gap, complexified Combes–Thomas bound, and determinant estimate)

1. For every $N_t, L \ge 2$, $\epsilon \ge 0$, and $U \in SU(3)^E$ with $\max_p \|I_3 - U_p\|_{\mathrm{op}} \le \epsilon$, we have $H_W(U)^2 \ge (1 - 30\epsilon) I$. In particular, for $U \in \mathcal{A}_{\epsilon_1}$ with $\epsilon_1 \in (0, 1/40]$, $H_W(U)^2 \ge \frac{1}{4} I$ and $\|(H_W(U) + it I)^{-1}\|_{\mathrm{op}} \le (1/4 + t^2)^{-1/2}$ for all $t \in \mathbb{R}$.
2. Let $R \ge 1$, $L \ge 4R + 2$, $B_{2R} := \{-2R, \dots, 2R\}^3 \subset \mathbb{Z}_L^3$, $B_{2R-1} := \{-2R+1, \dots, 2R-1\}^3$, and let $E_{\mathrm{in}}$ be the set of links with **both** endpoints in $\mathbb{Z}_{N_t} \times B_{2R-1}$, so $K_{\mathrm{ov}} := |E_{\mathrm{in}}| = N_t (4R-1)^2 (16R-7)$. Set $\kappa := 1/32$ and $d(t, \mathbf{x}) := \sum_{j=1}^3 d_L(x_j, \{-2R, \dots, 2R\})$, where $d_L$ is the cyclic distance on $\mathbb{Z}_L$. Then $\sum_{x \in \Lambda} e^{-2\kappa d(x)} \le N_t (4R + 33)^3$.
3. Suppose $U^{(0)}, U^{\mathrm{ref}} \in \mathcal{A}_{\epsilon_1}$ ($\epsilon_1 \le 1/40$) and $U \in GL(3, \mathbb{C})^E$ satisfy $U_e = U_e^{(0)}$ for all $e \notin E_{\mathrm{in}}$ and
   $$
   \max\bigl(\|U_e - U_e^{\mathrm{ref}}\|_{\mathrm{op}}, \, \|U_e^{-1} - (U_e^{\mathrm{ref}})^\dagger\|_{\mathrm{op}}\bigr) \le \frac{1}{64} \qquad \text{for all } e \in E.
   $$
   Then $H_W(U) + it I$ is invertible for all $t \in \mathbb{R}$, the operator $S(U) := \frac{2}{\pi} \int_0^\infty H_W(U)(H_W(U)^2 + t^2 I)^{-1} \, dt$ converges absolutely (agreeing with $\operatorname{sgn}(H_W(U))$ when $U \in SU(3)^E$, and depending holomorphically on $z$ for any holomorphic family $U(z)$ satisfying the bound), and
   $$
   \|e^{\kappa d}(S(U) - S(U^{(0)}))\|_{\mathrm{HS}} \le 36 \sqrt{12 N_t (4R - 1)^3}.
   $$
   Consequently, for every $\hat m \in (0, 1]$, setting $W(U^{(0)}) := \|\hat D_{\mathrm{ov}}(\hat m; U^{(0)})^{-1} e^{-\kappa d}\|_{\mathrm{HS}}^2$,
   $$
   \left| \frac{\det \hat D_{\mathrm{ov}}(\hat m; U)}{\det \hat D_{\mathrm{ov}}(\hat m; U^{(0)})} \right| \le \exp\!\left( 36 \sqrt{12 N_t (4R - 1)^3 \, W(U^{(0)})} \right).
   $$

*Proof.* (1) Write $T_\mu = T_\mu(U)$, $S_\mu := T_\mu - T_\mu^\dagger$, $\nabla_\mu := T_\mu - I$, and $L_\mu := 2I - T_\mu - T_\mu^\dagger = \nabla_\mu^\dagger \nabla_\mu \ge 0$. Because $s_0(t, \mathbf{x})$ is independent of $\mathbf{x}$ and $s_j \equiv 1$, for every $\mu \ne \nu$ we have $([T_\mu, T_\nu]\psi)(x) = s_\mu(x) s_\nu(x) \bigl(U_\mu(x) U_\nu(x+\hat\mu) - U_\nu(x) U_\mu(x+\hat\nu)\bigr)\psi(x+\hat\mu+\hat\nu)$, whose matrix factor has operator norm $\|U_{p(x,\mu,\nu)} - I_3\|_{\mathrm{op}} \le \epsilon$. Thus $\|[T_\mu, T_\nu]\|_{\mathrm{op}} \le \epsilon$, and by $[T_\mu, T_\nu^\dagger] = -T_\nu^\dagger [T_\mu, T_\nu] T_\nu^\dagger$ and taking adjoints, $\|[T_\mu^\#, T_\nu^\#]\|_{\mathrm{op}} \le \epsilon$ for all four choices of adjoints. Hence $\|[S_\mu, S_\nu]\|_{\mathrm{op}} \le 4\epsilon$, $\|[S_\mu, L_\nu]\|_{\mathrm{op}} \le 4\epsilon$, and $\|[\nabla_\mu, L_\nu]\|_{\mathrm{op}} = \|[T_\mu, -T_\nu - T_\nu^\dagger]\|_{\mathrm{op}} \le 2\epsilon$.

Since $D_W = -I + \frac{1}{2}\sum_\mu (L_\mu + \gamma_\mu S_\mu)$ and $D_W^\dagger = -I + \frac{1}{2}\sum_\mu (L_\mu - \gamma_\mu S_\mu)$, and for each $\mu$ we have $L_\mu^2 - S_\mu^2 = (4 - 4(T_\mu + T_\mu^\dagger) + T_\mu^2 + 2 + (T_\mu^\dagger)^2) - (T_\mu^2 - 2 + (T_\mu^\dagger)^2) = 4 L_\mu$ and $[L_\mu, S_\mu] = 0$, the linear $-\sum_\mu L_\mu$ cancels the diagonal $\frac{1}{4}\sum_\mu (L_\mu^2 - S_\mu^2)$. Using $\{\gamma_\mu, \gamma_\nu\} = 0$ for $\mu \ne \nu$ and relabeling $\mu \leftrightarrow \nu$ in the cross terms gives (verified symbolically in `verify.py`, following [7, App. C])
$$
H_W^2 = D_W^\dagger D_W = I + \frac{1}{4} \sum_{\mu \ne \nu} \left( L_\mu L_\nu - \frac{1}{2} \gamma_\mu \gamma_\nu [S_\mu, S_\nu] - \gamma_\mu [S_\mu, L_\nu] \right).
$$
Writing $L_\mu L_\nu = \nabla_\mu^\dagger L_\nu \nabla_\mu + \nabla_\mu^\dagger [\nabla_\mu, L_\nu]$, we have $\nabla_\mu^\dagger L_\nu \nabla_\mu \ge 0$ and $\|\nabla_\mu^\dagger [\nabla_\mu, L_\nu]\|_{\mathrm{op}} \le 2 \cdot 2\epsilon = 4\epsilon$. For each of the $12$ ordered pairs $\mu \ne \nu$, the non-positive remainder has operator norm at most $4\epsilon + \frac{1}{2}(4\epsilon) + 4\epsilon = 10\epsilon$. Taking $\operatorname{Re}\langle \psi, H_W^2 \psi \rangle$ gives $H_W^2 \ge (1 - \frac{12}{4} \cdot 10\epsilon) I = (1 - 30\epsilon) I$. At $\epsilon \le 1/40$, $1 - 30\epsilon \ge 1/4$, and the resolvent bound follows from the spectral theorem.

(2) With $S_0 := 4R - 1$, $E_{\mathrm{in}}$ has $N_t S_0^3$ temporal links and $3 N_t (S_0 - 1) S_0^2$ spatial links (since $L \ge 4R + 2 > S_0 + 1$), giving $N_t S_0^2 (4 S_0 - 3) = N_t (4R-1)^2 (16R-7)$. Since $d$ is additive across the three spatial coordinates and independent of $t$,
$$
\sum_{x_j \in \mathbb{Z}_L} e^{-2\kappa d_L(x_j, \{-2R,\dots,2R\})} \le (4R + 1) + 2 \sum_{k=1}^\infty e^{-2\kappa k} = 4R + 1 + \frac{2}{e^{1/16} - 1} < 4R + 33,
$$
because $e^{1/16} - 1 > 1/16$ gives $2/(e^{1/16} - 1) < 32$. Cubing and multiplying by $N_t$ yields $\sum_{x \in \Lambda} e^{-2\kappa d(x)} \le N_t (4R + 33)^3$.

(3) By the same $P_\mu^\mp$-orthogonality as in Lemma 3.2(2), $\|H_W(U) - H_W(U^{\mathrm{ref}})\|_{\mathrm{op}} \le 4 \cdot \frac{1}{64} = \frac{1}{16}$, and $\|U_e\|_{\mathrm{op}}, \|U_e^{-1}\|_{\mathrm{op}} \le 1 + \frac{1}{64}$. For $\tilde\kappa \in \{0, \kappa\}$, set $H_{\tilde\kappa}(U) := e^{\tilde\kappa d} H_W(U) e^{-\tilde\kappa d}$. Since $d(x + \hat 0) = d(x)$ and $|d(x) - d(x \pm \hat j)| \le 1$ for $j = 1, 2, 3$, we have $|e^{\tilde\kappa(d(x) - d(x \pm \hat j))} - 1| \le e^{\kappa} - 1$ (as $1 - e^{-\kappa} < e^\kappa - 1$). Thus
$$
\|H_{\tilde\kappa}(U) - H_W(U)\|_{\mathrm{op}} \le 3 (e^{1/32} - 1)\left(1 + \frac{1}{64}\right) < \frac{1}{8}
$$
(certified in `verify.py`; also elementary from $e^{1/32} - 1 < \frac{1/32}{1 - 1/32} = \frac{1}{31}$, giving $\frac{195}{1984} < \frac{1}{8}$). Hence $\|H_{\tilde\kappa}(U) - H_W(U^{\mathrm{ref}})\|_{\mathrm{op}} < \frac{1}{16} + \frac{1}{8} = \frac{3}{16} < \frac{1}{4}$. Because $\|(H_W(U^{\mathrm{ref}}) + it I)^{-1}\|_{\mathrm{op}} \le (1/4 + t^2)^{-1/2} \le 2$, the Neumann series gives invertibility of $H_{\tilde\kappa}(U) + it I$ and
$$
\|(H_{\tilde\kappa}(U) + it I)^{-1}\|_{\mathrm{op}} \le \frac{(1/4 + t^2)^{-1/2}}{1 - 2 \cdot (1/4)} = \frac{2}{\sqrt{1/4 + t^2}} \qquad \text{for all } t \in \mathbb{R}.
$$
Since $2 H (H^2 + t^2 I)^{-1} = (H + it I)^{-1} + (H - it I)^{-1}$ and $\|(H_W(U)^2 + t^2 I)^{-1}\|_{\mathrm{op}} = \|(H_W(U) + it I)^{-1}(H_W(U) - it I)^{-1}\|_{\mathrm{op}} \le 4/(1/4 + t^2)$, the integral defining $S(U)$ converges absolutely and uniformly on bounded sets of such $U$, so it is holomorphic by Morera's theorem and Fubini's theorem; for Hermitian $H$, $\frac{2}{\pi} \int_0^\infty \lambda (\lambda^2 + t^2)^{-1} dt = \operatorname{sgn}(\lambda)$ for $\lambda \ne 0$. Writing $S(U) = \lim_{\Lambda_t \to \infty} \frac{1}{\pi} \int_{-\Lambda_t}^{\Lambda_t} (H_W(U) + it I)^{-1} dt$ and applying the resolvent identity to $\Delta H := H_W(U) - H_W(U^{(0)})$ gives
$$
e^{\kappa d}\bigl(S(U) - S(U^{(0)})\bigr) = -\frac{1}{\pi} \int_{-\infty}^\infty (H_\kappa(U) + it I)^{-1} (e^{\kappa d} \Delta H) (H_W(U^{(0)}) + it I)^{-1} \, dt.
$$
Because $U$ and $U^{(0)}$ agree outside $E_{\mathrm{in}}$, the range of $\Delta H$ lies in $\ell^2(\mathbb{Z}_{N_t} \times B_{2R-1}; \mathbb{C}^{12})$, where $d \equiv 0$. Thus $e^{\kappa d} \Delta H = \Delta H$ and $\operatorname{rank}(\Delta H) \le 12 N_t (4R - 1)^3$. Moreover, $\|\Delta H\|_{\mathrm{op}} \le \|H_W(U) - H_W(U^{\mathrm{ref}})\|_{\mathrm{op}} + \|H_W(U^{\mathrm{ref}}) - H_W(U^{(0)})\|_{\mathrm{op}} \le \frac{1}{16} + 4 \cdot 2 < 9$, so $\|\Delta H\|_{\mathrm{HS}} \le \sqrt{\operatorname{rank}(\Delta H)} \, \|\Delta H\|_{\mathrm{op}} \le 9 \sqrt{12 N_t (4R - 1)^3}$. Using $\|A B C\|_{\mathrm{HS}} \le \|A\|_{\mathrm{op}} \|B\|_{\mathrm{HS}} \|C\|_{\mathrm{op}}$ and $\frac{1}{\pi} \int_{-\infty}^\infty \frac{2}{1/4 + t^2} \, dt = 4$, we obtain $\|e^{\kappa d}(S(U) - S(U^{(0)}))\|_{\mathrm{HS}} \le 36 \sqrt{12 N_t (4R - 1)^3}$.

Finally, $\hat D_{\mathrm{ov}}(\hat m; U^{(0)})$ is invertible for $\hat m \in (0, 1]$ (its eigenvalues satisfy $|\zeta|^2 = (1 - \hat m^2/4)\hat\lambda^2 + \hat m^2 \ge \hat m^2 > 0$). Put $\Delta := \hat D_{\mathrm{ov}}(\hat m; U) - \hat D_{\mathrm{ov}}(\hat m; U^{(0)}) = (1 - \frac{\hat m}{2})\gamma_5 (S(U) - S(U^{(0)}))$, $X := \hat D_{\mathrm{ov}}(\hat m; U^{(0)})^{-1} e^{-\kappa d}$, and $Y := e^{\kappa d} \Delta$. By Schur triangularization of $XY$, there is an orthonormal basis $\{q_j\}$ of $\mathcal{H}$ such that the eigenvalues $\nu_j$ of $XY$ satisfy $\nu_j = \langle q_j, X Y q_j \rangle = \langle X^\dagger q_j, Y q_j \rangle$. By Cauchy–Schwarz, $\sum_j |\nu_j| \le \|X^\dagger\|_{\mathrm{HS}} \|Y\|_{\mathrm{HS}} = \|X\|_{\mathrm{HS}} \|Y\|_{\mathrm{HS}}$. Since $0 < 1 - \hat m/2 < 1$ and $\gamma_5$ is unitary and commutes with $e^{\kappa d}$, $|\det(I + XY)| = \prod_j |1 + \nu_j| \le \exp(\sum_j |\nu_j|) \le \exp(\sqrt{W(U^{(0)})} \cdot 36\sqrt{12 N_t (4R-1)^3})$. $\square$

### Lemma 4.2 (1D holomorphic strip propagation to the real axis)

Let $\rho \in (0, 1]$, $M > 0$, and let $f$ be holomorphic on $\Omega := (-2\rho, 1 + 2\rho) + i(-2\rho, 2\rho)$ with $f(0) = 1$ and $|f(z)| \le e^M$ on $\Omega$. For any $\delta_1 \in (0, \rho/64]$, set
$$
N := \lceil 4/\rho \rceil, \qquad A_* := \frac{\ln(\rho/\delta_1)}{\ln 8} \, 3^N M - M, \qquad D := \max\!\left(1, \, \left\lceil \frac{A_* + M + \ln 4}{\ln 10} \right\rceil\right).
$$
Then there exists $s_* \in [1 - \delta_1, 1 + \delta_1]$ such that $|f(s_*)| \ge \mu_* := \frac{1}{2} \, 6^{-D} e^{-A_*}$.

*Proof.* Since $f(0) = 1$, $f$ is not identically zero on the connected domain $\Omega$, so $M(x, r) := \max_{|z - x| \le r} |f(z)| > 0$ whenever $\overline{D(x, r)} \subset \Omega$. Set $x_k := k/N$ ($k = 0, \dots, N$) and $m_k := M(x_k, \rho/8)$. Since $x_{k+1} - x_k = 1/N \le \rho/4$, we have $\overline{D(x_k, \rho/8)} \subset \overline{D(x_{k+1}, 3\rho/8)} \subset \overline{D(x_{k+1}, \rho/2)}$, and $\overline{D(x_{k+1}, \rho)} \subset \Omega$. Applying Hadamard's three-circles theorem at $x_{k+1}$ with radii $\rho/8 < \rho/2 < \rho$ gives
$$
\ln m_k \le \ln M(x_{k+1}, \rho/2) \le \frac{\ln 2}{\ln 8} \ln m_{k+1} + \frac{\ln 4}{\ln 8} \ln M(x_{k+1}, \rho) \le \frac{1}{3} \ln m_{k+1} + \frac{2}{3} M,
$$
so $M - \ln m_{k+1} \le 3(M - \ln m_k)$. Since $m_0 \ge |f(0)| = 1$, induction gives $M - \ln m_N \le 3^N M$. Applying Hadamard's three-circles theorem once more at $x_N = 1$ with radii $\delta_1 < \rho/8 < \rho$ gives
$$
\ln m_N \le \frac{\ln 8}{\ln(\rho/\delta_1)} \ln M(1, \delta_1) + \left(1 - \frac{\ln 8}{\ln(\rho/\delta_1)}\right) M,
$$
so $M - \ln M(1, \delta_1) \le \frac{\ln(\rho/\delta_1)}{\ln 8}(M - \ln m_N) \le A_* + M$, i.e., $M(1, \delta_1) \ge e^{-A_*}$ (note $A_* > 0$ since $\rho/\delta_1 \ge 64 > 8$).

Expand $f(1 + w) = \sum_{n=0}^\infty a_n w^n$ on $|w| \le \rho$. By Cauchy's estimates, $|a_n| \le e^M \rho^{-n}$. For $P_D(w) := \sum_{n=0}^D a_n w^n$ and $|w| \le \delta_1 \le \rho/64$,
$$
|f(1 + w) - P_D(w)| \le e^M \sum_{n=D+1}^\infty 64^{-n} = \frac{1}{63} e^M 64^{-D} < e^M 64^{-D}.
$$
Interpolate $P_D$ at the $D + 1$ real nodes $w_j := -\delta_1 + \frac{2j}{D}\delta_1 \in [-\delta_1, \delta_1]$ ($j = 0, \dots, D$). For $|w| \le \delta_1$, $|w - w_k| \le 2\delta_1$ and $|w_j - w_k| = \frac{2\delta_1}{D}|j - k|$, so using $D! > (D/e)^D$ and $2e < 6$,
$$
\sum_{j=0}^D \prod_{k \ne j} \frac{|w - w_k|}{|w_j - w_k|} \le \sum_{j=0}^D \frac{D^D}{j!(D-j)!} = \frac{(2D)^D}{D!} < (2e)^D < 6^D.
$$
Let $m_{\mathrm{real}} := \max_{s \in [1-\delta_1, 1+\delta_1]} |f(s)|$, attained at some $s_* \in [1-\delta_1, 1+\delta_1]$. Then $\max_j |P_D(w_j)| \le m_{\mathrm{real}} + e^M 64^{-D}$, so
$$
e^{-A_*} \le M(1, \delta_1) \le 6^D (m_{\mathrm{real}} + e^M 64^{-D}) + e^M 64^{-D}.
$$
Since $6/64 = 3/32 < 1/10$, our choice of $D$ gives $e^M 64^{-D} \le 6^D e^M 64^{-D} \le e^M 10^{-D} \le \frac{1}{4} e^{-A_*}$. Hence $6^D m_{\mathrm{real}} \ge (1 - \frac{1}{4} - \frac{1}{4}) e^{-A_*} = \frac{1}{2} e^{-A_*}$, i.e., $|f(s_*)| \ge \mu_*$. $\square$

### Theorem 4.3 (Conditional no-gap theorem for exact $N_f = 2$ Neuberger overlap QCD on $\mathcal{A}_{\epsilon_1}$)

Fix $a > 0$, $N_t \ge 2$, $\epsilon_1 \in (0, 1/40]$, and a continuous, gauge-invariant, spatially translation-invariant gauge action $S_g : SU(3)^E \to \mathbb{R}$ with single-link oscillation at most $C_g < \infty$ on all of $SU(3)^E$ (uniformly in $L$). For $m \in (0, 1/a]$ ($\hat m = am$), consider the exact $N_f = 2$ Neuberger overlap Gibbs measure on $\mathcal{A}_{\epsilon_1}$:
$$
d\mathbb{P}_{L,m}(U) := Z_{L,m}^{-1} \mathbf{1}_{\mathcal{A}_{\epsilon_1}}(U) e^{-S_g(U)} \bigl[\det \hat D_{\mathrm{ov}}(\hat m; U)\bigr]^2 \, d\mu_E(U),
$$
and let $\mu_{L,m}^{\mathrm{ov}}$ be the averaged positive spectral measure of $D_{\mathrm{ov}}(U)$ (labeled by $\lambda = |z| \in (0, 2/a)$ as in Theorem 3.4(b)). Fix $0 < \lambda_1 < \lambda_2 \le 1/a$, and set $\hat\rho := a(\lambda_2 - \lambda_1)/2$, $R := \max(\lceil 24\pi / \hat\rho \rceil, \lceil 20 / \epsilon_1 \rceil)$, $\epsilon_0 := \frac{\epsilon_1}{100 R N_t}$, and $P_{2R}$ the set of all plaquettes with all four vertices in $\mathbb{Z}_{N_t} \times B_{2R}$.

**(a) Conditional lower bound.** Assume:
- **(H1) (Uniform resolvent trace):** There exists $C_\pi < \infty$ (necessarily $C_\pi \ge 3$ since $\|\hat D_{\mathrm{ov}}(\hat m)\|_{\mathrm{op}} \le 2$) such that
  $$
  \limsup_{m \to 0^+} \limsup_{L \to \infty} \frac{1}{N_t L^3} \mathbb{E}_{L,m}\!\left[\operatorname{Tr}\bigl((\hat D_{\mathrm{ov}}(\hat m; U)^\dagger \hat D_{\mathrm{ov}}(\hat m; U))^{-1}\bigr)\right] \le C_\pi.
  $$
  (In terms of the bare Ginsparg–Wilson pion susceptibility $\chi_{\pi, L, m}^{\mathrm{GW}}$ of Section 7, this trace is bounded above by $\frac{1}{2} a^2 \chi_{\pi, L, m}^{\mathrm{GW}} + 4$ for all $\hat m \in (0, 1]$.)
- **(H2) (Locally smooth box probability):** There exists $p_0 \in (0, 1]$ such that
  $$
  \liminf_{m \to 0^+} \liminf_{L \to \infty} \mathbb{P}_{L,m}\!\left(\max_{p \in P_{2R}} \|I_3 - U_p\|_{\mathrm{op}} \le \epsilon_0\right) \ge p_0.
  $$

Set $W_0 := \frac{8}{p_0} N_t (4R + 33)^3 C_\pi$, $M := 36 \sqrt{12 N_t (4R - 1)^3 W_0}$, $\rho := 1/1024$, $\rho_2 := 1/128$, $\eta := \hat\rho / 64$, $\delta_1 := \min(\rho/64, \eta/10)$, let $\mu_*$ be given by Lemma 4.2 for $(\rho, M, \delta_1)$, and set $\eta_2 := \min\bigl(\eta/2, \, \epsilon_1/32, \, \frac{\rho_2 \mu_*}{2\pi e^M}\bigr)$ and $K_{\mathrm{ov}} := N_t (4R-1)^2 (16R-7)$. Then every vague limit point $\mu_0^{\mathrm{ov}}$ ($L \to \infty$ first, then $m \to 0^+$) satisfies
$$
\mu_0^{\mathrm{ov}}([\lambda_1, \lambda_2]) \ge \frac{p_0 \, \mu_*^2}{16 a^4 N_t (2R - 1)^3} \, e^{-K_{\mathrm{ov}} C_g} \left( \frac{8}{5\pi^8} \left(\frac{\eta_2}{6}\right)^{11} \right)^{K_{\mathrm{ov}}} > 0.
$$

**(b) Verification of (H2) at weak Wilson coupling.** Let $S_g(U) = \beta_g \sum_p (1 - \frac{1}{3}\operatorname{Re}\operatorname{Tr} U_p)$ with $\beta_g \ge \max(16/\epsilon_1^2, (32 N_t)^2)$, and set $\delta_0 := \beta_g^{-1/2}$ and $C_0(N_t) := 24\ln(8 N_t) + 48 + 44\ln 6 + 4\ln(\frac{5}{8}\pi^8)$. Then for all $L \ge 4R + 2$ and all $m \in (0, 1/a]$,
$$
\mathbb{P}_{L,m}\!\left(\max_{p \in P_{2R}} \|I_3 - U_p\|_{\mathrm{op}} > \epsilon_0\right) \le \frac{6 N_t (4R + 1)^3}{\epsilon_0^2 \, \beta_g} \bigl(22 \ln \beta_g + C_0(N_t)\bigr).
$$
Hence for every $\varepsilon \in (0, 1/a]$, applying this to $[\lambda_1, \lambda_2] = [\varepsilon/4, 3\varepsilon/4]$, there exists $\beta_0(\varepsilon, N_t, \epsilon_1) < \infty$ such that (H2) holds with $p_0 = 1/2$ for all $\beta_g \ge \beta_0(\varepsilon, N_t, \epsilon_1)$. In particular, whenever $\beta_g \ge \max(16/\epsilon_1^2, (32 N_t)^2, e^{C_0(N_t)/22})$ satisfies $\bigl\lfloor \bigl(\frac{\epsilon_1^2 \beta_g}{6.6 \times 10^8 N_t^3 \ln \beta_g}\bigr)^{1/5} \bigr\rfloor \ge \lceil 20/\epsilon_1 \rceil$ and **(H1) holds at that $\beta_g$**, every vague limit point $\mu_0^{\mathrm{ov}}$ obeys
$$
a \lambda_g \le 144\pi \left(\frac{6.6 \times 10^8 N_t^3}{\epsilon_1^2}\right)^{1/5} \left(\frac{\ln \beta_g}{\beta_g}\right)^{1/5}.
$$

*Proof.* First note the resolvent-to-$\chi_\pi^{\mathrm{GW}}$ bound. For $\hat m \in (0, 1]$, on a zero mode ($\hat\lambda = 0$) both $(\hat D_{\mathrm{ov}}(\hat m)^\dagger \hat D_{\mathrm{ov}}(\hat m))^{-1}$ and $\hat G^\dagger \hat G$ (where $\hat G = (I - \frac{1}{2} a D_{\mathrm{ov}})\hat D_{\mathrm{ov}}(\hat m)^{-1}$) equal $\hat m^{-2}$; on a doubler mode ($\hat\lambda = 2$) they equal $1/4 \le 1/3$ and $0$; on a nonreal mode with $\hat\lambda \in (0, 2)$ and $\tilde\lambda_{\mathrm{lat}}^2 = \hat\lambda^2 / (1 - \hat\lambda^2/4)$,
$$
\frac{1}{(1 - \hat m^2/4)\hat\lambda^2 + \hat m^2} - \frac{1}{\tilde\lambda_{\mathrm{lat}}^2 + \hat m^2} = \frac{\hat\lambda^2 / 4}{(1 - \hat m^2/4)\hat\lambda^2 + \hat m^2} \le \frac{1}{4(1 - \hat m^2/4)} \le \frac{1}{3}.
$$
Summing over all $12 N_t L^3$ modes gives $(N_t L^3)^{-1} \operatorname{Tr}((\hat D_{\mathrm{ov}}(\hat m)^\dagger \hat D_{\mathrm{ov}}(\hat m))^{-1}) \le (N_t L^3)^{-1} \operatorname{Tr}(\hat G^\dagger \hat G) + 4$, whose expectation is $\frac{1}{2} a^2 \chi_{\pi, L, m}^{\mathrm{GW}} + 4$ (and since each eigenvalue of $\hat D_{\mathrm{ov}}(\hat m)$ has modulus $\le 2$, the trace is at least $12/4 = 3$). Also $Z_{L,m} > 0$ because $\prod_{e \in E} B_{\epsilon_1/4}(I_3) \subset \mathcal{A}_{\epsilon_1}$ has positive Haar measure and $\det \hat D_{\mathrm{ov}}(\hat m; U) > 0$ everywhere on $\mathcal{A}_{\epsilon_1}$.

We also record two elementary $SU(3)$ logarithm facts. (i) If $Q \in SU(3)$ obeys $\|Q - I_3\|_{\mathrm{op}} \le \delta < 1$, its eigenvalues $e^{i\vartheta_a}$ ($\vartheta_a \in (-\pi, \pi]$) satisfy $2\sin(|\vartheta_a|/2) \le \delta < 1$, so $|\vartheta_a| < \pi/3$ (forcing $\vartheta_1 + \vartheta_2 + \vartheta_3 = 0$ since the sum lies in $2\pi\mathbb{Z} \cap (-\pi, \pi)$) and $|\vartheta_a| \le \frac{\pi}{2}\delta$ (by Jordan's inequality); diagonalizing gives a traceless Hermitian $H_Q$ with $Q = e^{i H_Q}$ and $\|H_Q\|_{\mathrm{op}} \le \frac{\pi}{2}\delta$. (ii) For any $P \in SU(3)$, pick $\psi_1, \psi_2, \psi_3 \in (-\pi, \pi]$ with $e^{i\psi_a}$ its eigenvalues; then $\psi_1 + \psi_2 + \psi_3 \in \{-2\pi, 0, 2\pi\}$. If the sum is $2\pi$, subtract $2\pi$ from the largest $\psi_a \ge 2\pi/3$ (landing in $[-4\pi/3, -\pi]$); if $-2\pi$, add $2\pi$ to the smallest $\psi_a \le -2\pi/3$ (landing in $(\pi, 4\pi/3]$). Thus $\psi_1 + \psi_2 + \psi_3 = 0$ and $\max_a |\psi_a| \le 4\pi/3$.

*Proof of (a).* Set $\mathcal{F} := \{U \in \mathcal{A}_{\epsilon_1} : \max_{p \in P_{2R}} \|I_3 - U_p\|_{\mathrm{op}} \le \epsilon_0\}$ and $\mathcal{G} := \mathcal{F} \cap \{W(U) \le W_0\}$. By (H1) and (H2), there exists $m_1 \in (0, 1/a]$ such that for every $m \in (0, m_1)$ and all sufficiently large $L \ge 4R + 2$, we have $\mathbb{P}_{L,m}(\mathcal{F}) \ge \frac{3}{4} p_0$ and $(N_t L^3)^{-1} \mathbb{E}_{L,m}[\operatorname{Tr}((\hat D_{\mathrm{ov}}(\hat m)^\dagger \hat D_{\mathrm{ov}}(\hat m))^{-1})] \le 2 C_\pi$. Since $d(t, \mathbf{x})$ is independent of $t$, spatial translation invariance and Lemma 4.1(2) give
$$
\mathbb{E}_{L,m}[W(U)] = \left(\sum_{\mathbf{x} \in \mathbb{Z}_L^3} e^{-2\kappa d(0, \mathbf{x})}\right) \frac{1}{L^3} \mathbb{E}_{L,m}\!\left[\operatorname{Tr}\bigl((\hat D_{\mathrm{ov}}(\hat m)^\dagger \hat D_{\mathrm{ov}}(\hat m))^{-1}\bigr)\right] \le 2 C_\pi N_t (4R + 33)^3 = \frac{p_0}{4} W_0.
$$
By Markov's inequality, $\mathbb{P}_{L,m}(W(U) > W_0) \le p_0/4$, so $\mathbb{P}_{L,m}(\mathcal{G}) \ge p_0/2$.

Let $B_{R-1} := \{-R+1, \dots, R-1\}^3$ (side $2R - 1$), let $\mathcal{E}_0 \subset \mathcal{A}_{\epsilon_1}$ be the measurable event of Lemma 2.4(1) for $H_{\mathrm{ov}}(0; U)$ and $B_{R-1}$, and write $w(U) := e^{-S_g(U)} [\det \hat D_{\mathrm{ov}}(\hat m; U)]^2$ on $\mathcal{A}_{\epsilon_1}$. Split $U = (U_{\mathrm{in}}, U_{\mathrm{ext}})$ according to $E = E_{\mathrm{in}} \sqcup (E \setminus E_{\mathrm{in}})$. Fix any $U_{\mathrm{ext}}$ for which the slice $\mathcal{G}_{U_{\mathrm{ext}}} := \{U_{\mathrm{in}} \in SU(3)^{E_{\mathrm{in}}} : (U_{\mathrm{in}}, U_{\mathrm{ext}}) \in \mathcal{G}\}$ is nonempty. Because $\mathcal{A}_{\epsilon_1}$ is closed and $U_p, W, w$ are continuous on $\mathcal{A}_{\epsilon_1}$, $\mathcal{G}_{U_{\mathrm{ext}}}$ is compact; choose $U_{\mathrm{in}}^{(0)} \in \mathcal{G}_{U_{\mathrm{ext}}}$ maximizing $w(\cdot, U_{\mathrm{ext}})$ on $\mathcal{G}_{U_{\mathrm{ext}}}$, and set $U^{(0)} := (U_{\mathrm{in}}^{(0)}, U_{\mathrm{ext}})$.

*Axial gauge and temporal spreading.* Define a gauge transformation $g_1 : \Lambda \to SU(3)$ (acting as $(U^g)_\mu(x) = g(x) U_\mu(x) g(x+\hat\mu)^\dagger$, with $g_1 = I_3$ outside $\mathbb{Z}_{N_t} \times B_{2R}$) as follows. At $t = 0$, fix the spanning tree $\mathcal{T}$ of $B_{2R}$ rooted at $\mathbf{0}$ stepping first along $x_1$, then $x_2$, then $x_3$, and choose $g_1(0, \mathbf{x})$ so that every link of $\mathcal{T}$ becomes $I_3$. Then for $\tilde U := (U^{(0)})^{g_1}$ at $t = 0$: $\tilde U_3 = I_3$; stepping in $x_3$ from $0$ by $|x_3| \le 2R$ plaquettes in $P_{2R}$ gives $\|\tilde U_2(0, \mathbf{x}) - I_3\|_{\mathrm{op}} \le 2R \epsilon_0$; stepping in $x_2$ (at $x_3 = 0$) and then in $x_3$ gives $\|\tilde U_1(0, \mathbf{x}) - I_3\|_{\mathrm{op}} \le 4R \epsilon_0$. Next, for each $\mathbf{x} \in B_{2R}$, choose $g_1(t, \mathbf{x})$ ($t = 1, \dots, N_t - 1$) so that $\tilde U_0(t, \mathbf{x}) = I_3$ for $0 \le t \le N_t - 2$, and set $P(\mathbf{x}) := \tilde U_0(N_t - 1, \mathbf{x})$. Stepping from $t = 0$ to $t$ across $(0, j)$ plaquettes in $P_{2R}$ gives $\|\tilde U_j(t, \mathbf{x}) - \tilde U_j(0, \mathbf{x})\|_{\mathrm{op}} \le t \epsilon_0 \le (N_t - 1)\epsilon_0$, hence $\|\tilde U_j(t, \mathbf{x}) - I_3\|_{\mathrm{op}} \le (4R + N_t - 1)\epsilon_0 \le 5 R N_t \epsilon_0$ (since $R \ge 1, N_t \ge 2$). Along any edge $(\mathbf{x}, \mathbf{x}+\hat j)$ of $\mathcal{T}$, $\tilde U_j(0, \mathbf{x}) = I_3$ and $\|\tilde U_j(N_t - 1, \mathbf{x}) - I_3\|_{\mathrm{op}} \le (N_t - 1)\epsilon_0$, so the $(0, j)$ plaquette at $t = N_t - 1$ gives $\|P(\mathbf{x}) - P(\mathbf{x}+\hat j)\|_{\mathrm{op}} \le \epsilon_0 + (N_t - 1)\epsilon_0 = N_t \epsilon_0$. Since every $\mathbf{x} \in B_{2R}$ has tree distance $|x_1| + |x_2| + |x_3| \le 6R$ from $\mathbf{0}$, $\|P(\mathbf{x}) - P(\mathbf{0})\|_{\mathrm{op}} \le 6 R N_t \epsilon_0$.

Choose $V_0 \in SU(3)$ diagonalizing $P(\mathbf{0})$, so by fact (ii), $V_0 P(\mathbf{0}) V_0^\dagger = e^{i N_t X_0}$ with $X_0 = \frac{1}{N_t}\operatorname{diag}(\psi_1, \psi_2, \psi_3)$ traceless real and $\|X_0\|_{\mathrm{op}} \le \frac{4\pi}{3 N_t} \le \frac{2\pi}{3}$. Apply the further gauge transformation $g_2(t, \mathbf{x}) := e^{-i t X_0} V_0$ on $\mathbb{Z}_{N_t} \times B_{2R}$ ($I_3$ outside), setting $g := g_2 g_1$ and $\hat U := (U^{(0)})^g$. Then for all $\mathbf{x} \in B_{2R}$: $\hat U_0(t, \mathbf{x}) = e^{i X_0}$ for $0 \le t \le N_t - 2$; $\hat U_0(N_t - 1, \mathbf{x}) = e^{i X_0} Q(\mathbf{x})$ with $Q(\mathbf{x}) := V_0 P(\mathbf{0})^\dagger P(\mathbf{x}) V_0^\dagger$ obeying $\|Q(\mathbf{x}) - I_3\|_{\mathrm{op}} \le 6 R N_t \epsilon_0 = \frac{6}{100}\epsilon_1 < 1$; and every spatial link $e = ((t, \mathbf{x}), j)$ with both endpoints in $B_{2R}$ obeys $\|\hat U_e - I_3\|_{\mathrm{op}} \le 5 R N_t \epsilon_0 = \frac{5}{100}\epsilon_1 < 1$. By fact (i), $Q(\mathbf{x}) = e^{i Y(\mathbf{x})}$ and $\hat U_e = e^{i Z_e}$ for traceless Hermitian matrices obeying
$$
\|Y(\mathbf{x})\|_{\mathrm{op}} \le \frac{3\pi}{100} \epsilon_1 < \frac{1}{10} \epsilon_1 \le \frac{1}{400}, \qquad \|Z_e\|_{\mathrm{op}} \le \frac{5\pi}{200} \epsilon_1 < \frac{1}{12} \epsilon_1 < \frac{1}{400}.
$$

*Holomorphic path.* Set $\hat\lambda_0 := a(\lambda_1 + \lambda_2)/2 \in (0, 1)$, $\theta := 2\arcsin(\hat\lambda_0/2) \in (0, \pi/3)$ (so $\lambda_{\mathrm{ov}}(\theta) = 2\sin(\theta/2) = \hat\lambda_0$), $\phi := -\pi/N_t + \theta$, and $X_1 := \operatorname{diag}(\phi, -\phi, 0)$. Since $N_t \ge 2$, $\phi \in (-\pi/2, \pi/3)$, so $\|X_1\|_{\mathrm{op}} \le \pi/2$, $[X_0, X_1] = 0$, and $\|X_1 - X_0\|_{\mathrm{op}} \le \frac{2\pi}{3} + \frac{\pi}{2} = \frac{7\pi}{6} < 4$. Define $\chi(\mathbf{x}) := \min\bigl(1, \max(0, 2 - \|\mathbf{x}\|_\infty / R)\bigr)$ for $\mathbf{x} \in B_{2R}$ (so $\chi = 1$ on $B_R := \{-R, \dots, R\}^3$, $\chi = 0$ when $\|\mathbf{x}\|_\infty = 2R$, and $|\chi(\mathbf{x}) - \chi(\mathbf{x}+\hat j)| \le 1/R$), and $\chi_e := \min(\chi(\mathbf{x}), \chi(\mathbf{x}+\hat j))$ for spatial links $e = ((t, \mathbf{x}), j)$ inside $B_{2R}$. For $z \in \mathbb{C}$, define $\hat U(z) \in SL(3, \mathbb{C})^E$ by setting, for links inside $\mathbb{Z}_{N_t} \times B_{2R}$,
$$
\hat U_0(z; t, \mathbf{x}) := e^{i(X_0 + z\chi(\mathbf{x})(X_1 - X_0))} \quad (0 \le t \le N_t - 2), \qquad
\hat U_0(z; N_t - 1, \mathbf{x}) := e^{i(X_0 + z\chi(\mathbf{x})(X_1 - X_0))} e^{i(1 - z\chi(\mathbf{x})) Y(\mathbf{x})},
$$
$$
\hat U_e(z) := e^{i(1 - z\chi_e) Z_e} \quad (\text{spatial } e),
$$
and $\hat U_e(z) := \hat U_e$ for all other links. Since $\chi = 0$ on $\partial B_{2R}$, we have $\hat U_e(z) = \hat U_e$ for every $e \notin E_{\mathrm{in}}$. Conjugating back, $U(z) := \hat U(z)^{g^{-1}}$ satisfies $U(0) = U^{(0)}$ and $U_e(z) = U_e^{(0)}$ for all $e \notin E_{\mathrm{in}}$.

Check admissibility for real $s \in [-1/8, 9/8]$ (so $|s| \le 9/8$ and $|1 - s u| \le 9/8$ for all $u \in [0, 1]$). Every plaquette $p \notin P_{2R}$ contains no link of $E_{\mathrm{in}}$ (any neighbor of $B_{2R-1}$ lies in $B_{2R}$), so $U_p(s) = U_p^{(0)}$ and $\|I_3 - U_p(s)\|_{\mathrm{op}} \le \epsilon_1$. For a spatial plaquette $p \in P_{2R}$, each of its four unitary links satisfies $\|\hat U_e(s) - I_3\|_{\mathrm{op}} \le \frac{9}{8} \cdot \frac{1}{12}\epsilon_1$, so telescoping gives $\|I_3 - U_p(s)\|_{\mathrm{op}} \le \frac{3}{8}\epsilon_1 < \frac{3}{4}\epsilon_1$. For a temporal plaquette $p \in P_{2R}$ at $(t, \mathbf{x})$ in direction $j$, put $A_1 := e^{i(X_0 + s\chi(\mathbf{x})(X_1 - X_0))}$ and $A_2 := e^{i(X_0 + s\chi(\mathbf{x}+\hat j)(X_1 - X_0))}$. Because $[X_0, X_1] = 0$, $\frac{9}{8} \cdot \frac{7\pi}{6} = \frac{21\pi}{16} < 5$, and $R \ge 20/\epsilon_1$, we have $\|I_3 - A_1 A_2^\dagger\|_{\mathrm{op}} \le |s| \|X_1 - X_0\|_{\mathrm{op}} / R < 5/R \le \frac{1}{4}\epsilon_1$. Comparing $\hat U_p(s)$ to $A_1 I_3 A_2^\dagger I_3$ by telescoping gives
$$
\|I_3 - U_p(s)\|_{\mathrm{op}} \le \frac{1}{4}\epsilon_1 + 2 \cdot \frac{9}{8} \cdot \frac{1}{10}\epsilon_1 + 2 \cdot \frac{9}{8} \cdot \frac{1}{12}\epsilon_1 = \frac{53}{80}\epsilon_1 < \frac{3}{4}\epsilon_1.
$$
Thus $U(s) \in \mathcal{A}_{\epsilon_1}$ for all $s \in [-1/8, 9/8]$.

Now let $z = s + iy \in \Omega = (-2\rho, 1 + 2\rho) + i(-2\rho, 2\rho)$ with $\rho = 1/1024$. Then $2\rho = 1/512 < 1/8$, so $s \in [-1/8, 9/8]$ and $|y| < 1/512$. Putting $u_1 := e^{4/512} - 1$ and $u_2 := e^{1/(512 \cdot 400)} - 1$, since $[X_0, X_1] = 0$, the first factor of $\hat U_0(z)$ (and its inverse) differs from its value at $s$ by at most $u_1$, and the second factor (as well as every spatial link) differs by at most $u_2$. Hence for every $e \in E$, both $\|U_e(z) - U_e(s)\|_{\mathrm{op}}$ and $\|U_e(z)^{-1} - U_e(s)^\dagger\|_{\mathrm{op}}$ are at most $u_1(1 + u_2) + u_2 < 1/64$ (certified in `verify.py`). By Lemma 4.1(3) (with $U^{\mathrm{ref}} = U(s)$), $f(z) := \det \hat D_{\mathrm{ov}}(\hat m; U(z)) / \det \hat D_{\mathrm{ov}}(\hat m; U^{(0)})$ is holomorphic on $\Omega$ with $f(0) = 1$ and $|f(z)| \le e^M$.

*Real-axis point and Schwarz-lemma ball.* By Lemma 4.2, there exists $s_* \in [1 - \delta_1, 1 + \delta_1]$ with $|f(s_*)| \ge \mu_*$. Set $U_* := U(s_*)$. For every $e$ incident to $\mathbb{Z}_{N_t} \times B_{R-1}$, both endpoints lie in $\mathbb{Z}_{N_t} \times B_R$, so $\chi = \chi_e = 1$, $\hat U_0(1; e) = W(\phi)$, $\hat U_j(1; e) = I_3$, and $\|\hat U_e(s_*) - \hat U_e(1)\|_{\mathrm{op}} \le (4 + \frac{1}{400})\delta_1 < 5\delta_1 \le \eta/2$.

Consider any $U = (U_{\mathrm{in}}, U_{\mathrm{ext}})$ with $U_{\mathrm{in}} \in \mathcal{B}_* := \prod_{e \in E_{\mathrm{in}}} B_{\eta_2}(U_{*,e})$.
1. *Admissibility:* Every $p \notin P_{2R}$ is unchanged ($U_p = U_p^{(0)}$), and every $p \in P_{2R}$ obeys $\|I_3 - U_p\|_{\mathrm{op}} \le \|I_3 - U_{*,p}\|_{\mathrm{op}} + 4\eta_2 < \frac{3}{4}\epsilon_1 + 4 \cdot \frac{\epsilon_1}{32} = \frac{7}{8}\epsilon_1 < \epsilon_1$. Thus $U \in \mathcal{A}_{\epsilon_1}$.
2. *Quasimode:* For every $e$ incident to $\mathbb{Z}_{N_t} \times B_{R-1}$, $\|U_e^g - \hat U_e(1)\|_{\mathrm{op}} \le \|U_e - U_{*,e}\|_{\mathrm{op}} + \|\hat U_e(s_*) - \hat U_e(1)\|_{\mathrm{op}} \le \eta_2 + \eta/2 \le \eta$. Applying Lemma 3.2(2) to $U^g$ on $B_{R-1}$ (which has box parameter $2R \ge 48\pi / \hat\rho$ and $L \ge 4R + 2 > 2R + 1$) gives a unit vector $\tilde\psi$ supported on $\mathbb{Z}_{N_t} \times B_{R-1}$ with $\|(H_{\mathrm{ov}}(0; U^g) - \lambda_0 I)\tilde\psi\|_2 \le \hat\rho / (a\sqrt{2})$. By gauge covariance, $\psi(x) := g(x)^\dagger \tilde\psi(x)$ has the same support, unit norm, and residual for $H_{\mathrm{ov}}(0; U)$, so $U \in \mathcal{E}_0$.
3. *Determinant:* Since $\eta_2 \le \epsilon_1/32 < 1$, fact (i) writes $U_{*,e}^\dagger U_e = e^{i H_e}$ with $H_e$ traceless Hermitian and $\|H_e\|_{\mathrm{op}} \le \tau_0 := \frac{\pi}{2}\eta_2$. Put $K_e := H_e / \tau_0$ ($\|K_e\|_{\mathrm{op}} \le 1$), and define $V(\zeta)$ by $V_e(\zeta) := U_{*,e} e^{i\zeta K_e}$ for $e \in E_{\mathrm{in}}$ and $V_e(\zeta) := U_e^{(0)}$ otherwise. On $|\zeta| \le \rho_2 = 1/128$ (in fact on a slightly larger open disk since $e^{1/128} - 1 < 1/64$ strictly), $\|V_e(\zeta) - U_{*,e}\|_{\mathrm{op}}$ and $\|V_e(\zeta)^{-1} - U_{*,e}^\dagger\|_{\mathrm{op}}$ are at most $e^{|\zeta|} - 1 < 1/64$. By Lemma 4.1(3) (with $U^{\mathrm{ref}} = U_*$), $h(\zeta) := \det \hat D_{\mathrm{ov}}(\hat m; V(\zeta)) / \det \hat D_{\mathrm{ov}}(\hat m; U^{(0)})$ is holomorphic and satisfies $|h(\zeta)| \le e^M$, hence $|h(\zeta) - h(0)| \le 2 e^M$, on $|\zeta| \le \rho_2$. Note $\tau_0 \le \frac{\rho_2 \mu_*}{4 e^M} < \rho_2$ (as $\mu_* < 1 < e^M$). By the Schwarz lemma,
   $$
   |h(\tau_0) - h(0)| \le \frac{2 e^M}{\rho_2} \tau_0 = \frac{\pi e^M}{\rho_2} \eta_2 \le \frac{\mu_*}{2}.
   $$
   Since $|h(0)| = |f(s_*)| \ge \mu_*$, we get $|h(\tau_0)| \ge \mu_*/2$, i.e., $[\det \hat D_{\mathrm{ov}}(\hat m; U)]^2 \ge \frac{\mu_*^2}{4} [\det \hat D_{\mathrm{ov}}(\hat m; U^{(0)})]^2$.
4. *Gauge action:* Telescoping $S_g$ over the $K_{\mathrm{ov}}$ links of $E_{\mathrm{in}}$ on $SU(3)^E$ gives $S_g(U) - S_g(U^{(0)}) \le K_{\mathrm{ov}} C_g$.

Therefore, using Lemma 2.2 ($r = 0$) and $\int_{\mathcal{G}_{U_{\mathrm{ext}}}} w \, d\mu_{\mathrm{in}} \le w(U^{(0)})$,
$$
\int_{(\mathcal{E}_0)_{U_{\mathrm{ext}}}} w(U_{\mathrm{in}}, U_{\mathrm{ext}}) \, d\mu_{\mathrm{in}} \ge \frac{\mu_*^2}{4} e^{-K_{\mathrm{ov}} C_g} \left(\frac{8}{5\pi^8}\left(\frac{\eta_2}{6}\right)^{11}\right)^{K_{\mathrm{ov}}} \int_{\mathcal{G}_{U_{\mathrm{ext}}}} w(U_{\mathrm{in}}, U_{\mathrm{ext}}) \, d\mu_{\mathrm{in}}.
$$
This also holds trivially when $\mathcal{G}_{U_{\mathrm{ext}}} = \emptyset$. Integrating over $U_{\mathrm{ext}}$ by Tonelli's theorem (no measurable selection of $U_{\mathrm{in}}^{(0)}$ is needed) and dividing by $Z_{L,m}$ gives $\mathbb{P}_{L,m}(\mathcal{E}_0) \ge \frac{p_0 \mu_*^2}{8} e^{-K_{\mathrm{ov}} C_g} \bigl(\frac{8}{5\pi^8}(\eta_2/6)^{11}\bigr)^{K_{\mathrm{ov}}}$. By spatial translation invariance, the same bound holds on every translate of $B_{R-1}$ (side $2R - 1$). Lemma 2.4 gives (a).

*Proof of (b).* Put $\mathcal{N} := N_t L^3$ and $\mathcal{S}(U) := \sum_p s(U_p) \ge 0$, and write $Z(\beta) := \int_{\mathcal{A}_{\epsilon_1}} e^{-\beta \mathcal{S}(U)} [\det \hat D_{\mathrm{ov}}(\hat m; U)]^2 \, d\mu_E(U)$. Since $\mathcal{S}$ is bounded, $\frac{d}{d\beta}\ln Z(\beta) = -\mathbb{E}_\beta[\mathcal{S}]$ and $\frac{d^2}{d\beta^2}\ln Z(\beta) = \operatorname{Var}_\beta(\mathcal{S}) \ge 0$, so $\beta \mapsto \mathbb{E}_\beta[\mathcal{S}]$ is nonincreasing and
$$
\beta_g \mathbb{E}_{\beta_g}[\mathcal{S}] \le \int_0^{\beta_g} \mathbb{E}_\beta[\mathcal{S}] \, d\beta = \ln Z(0) - \ln Z(\beta_g).
$$
Since $\dim\mathcal{H} = 12\mathcal{N}$ and $\|\hat D_{\mathrm{ov}}(\hat m; U)\|_{\mathrm{op}} \le 2$, we have $Z(0) \le 2^{24\mathcal{N}}$. To bound $Z(\beta_g)$ from below, restrict to $\mathcal{U}_0 := \prod_{e \in E} B_{\delta_0}(I_3)$, where $\delta_0 = \beta_g^{-1/2} \le \min(\epsilon_1/4, 1/(32 N_t))$. For every $U \in \mathcal{U}_0$:
- $\|I_3 - U_p\|_{\mathrm{op}} \le 4\delta_0 \le \epsilon_1$, so $U \in \mathcal{A}_{\epsilon_1}$;
- for any $V \in SU(3)$, $\|I_3 - V\|_F^2 = 2(3 - \operatorname{Re}\operatorname{Tr} V) = 6 s(V)$, so $s(U_p) \le \frac{1}{2}\|I_3 - U_p\|_{\mathrm{op}}^2 \le 8\delta_0^2$, and summing over the $6\mathcal{N}$ plaquettes gives $\beta_g \mathcal{S}(U) \le 48 \beta_g \delta_0^2 \mathcal{N} = 48\mathcal{N}$;
- at $U \equiv I_3$, Fourier modes have $p_0 = (2k+1)\pi / N_t$, $b(p) = -1 + \sum_{\mu=0}^3 (1 - \cos p_\mu)$, $s(p)^2 = \sum_{\mu=0}^3 \sin^2 p_\mu$, $h(p) = \sqrt{b(p)^2 + s(p)^2} \ge 1$, and $(a H_{\mathrm{ov}}(0; I_3)(p))^2 = 2(1 + b(p)/h(p)) I_4$. If $b(p) \ge 0$ (which always holds when $N_t = 2$ or $\cos p_0 \le 0$), this is $\ge 2 \ge \frac{4}{5 N_t^2}$. If $b(p) < 0$, then $N_t \ge 3$, $\cos p_0 > 0$ (so $|\sin p_0| \ge \sin(\pi/N_t) \ge 2/N_t$), $h(p)^2 \le 1 + 4 = 5$, and $2(1 + b/h) = \frac{2 s^2}{h(h - b)} \ge \frac{s^2}{h^2} \ge \frac{4}{5 N_t^2}$. Thus $|a H_{\mathrm{ov}}(0; I_3)| \ge \frac{2}{\sqrt{5} N_t} > \frac{1}{2 N_t}$. Since $\|H_W(U) - H_W(I_3)\|_{\mathrm{op}} \le 4\delta_0$ and both $U, I_3 \in \mathcal{A}_{\epsilon_1}$, the resolvent identity gives $\|S(U) - S(I_3)\|_{\mathrm{op}} \le \frac{1}{\pi}\int_{-\infty}^\infty \frac{4\delta_0}{1/4 + t^2} dt = 8\delta_0 \le \frac{1}{4 N_t}$. Hence every eigenvalue $\hat\lambda$ of $|a H_{\mathrm{ov}}(0; U)|$ satisfies $\hat\lambda \ge \frac{1}{2 N_t} - \frac{1}{4 N_t} = \frac{1}{4 N_t}$, so $(1 - \hat m^2/4)\hat\lambda^2 + \hat m^2 = \hat\lambda^2 + \hat m^2(1 - \hat\lambda^2/4) \ge (4 N_t)^{-2}$ and $[\det \hat D_{\mathrm{ov}}(\hat m; U)]^2 \ge (4 N_t)^{-24\mathcal{N}}$;
- by Lemma 2.2 ($r = 0$), $\mu_E(\mathcal{U}_0) \ge \bigl(\frac{8}{5\pi^8}(\delta_0/6)^{11}\bigr)^{4\mathcal{N}}$.

Combining these bounds gives $\mathcal{N}^{-1} \mathbb{E}_{\beta_g}[\mathcal{S}] \le \beta_g^{-1} \bigl(24\ln(8 N_t) + 48 + 44\ln(6/\delta_0) + 4\ln(\frac{5}{8}\pi^8)\bigr) = \beta_g^{-1}(22\ln\beta_g + C_0(N_t))$. Every plaquette in $P_{2R}$ has its base corner in $\mathbb{Z}_{N_t} \times B_{2R}$, and $\|I_3 - U_p\|_{\mathrm{op}}^2 \le \|I_3 - U_p\|_F^2 = 6 s(U_p)$. By a union bound, Markov's inequality, and spatial translation invariance,
$$
\mathbb{P}_{L,m}\!\left(\max_{p \in P_{2R}} \|I_3 - U_p\|_{\mathrm{op}} > \epsilon_0\right) \le \frac{6}{\epsilon_0^2} \sum_{\mathbf{x} \in B_{2R}} \sum_{t=0}^{N_t - 1} \sum_{\mu < \nu} \mathbb{E}_{L,m}[s(U_{p(t,\mathbf{x},\mu,\nu)})] = \frac{6 (4R + 1)^3}{\epsilon_0^2 L^3} \mathbb{E}_{L,m}[\mathcal{S}],
$$
which equals $\frac{6 N_t (4R+1)^3}{\epsilon_0^2} \mathcal{N}^{-1} \mathbb{E}_{L,m}[\mathcal{S}]$ and yields the stated bound.

For the asymptotic gap bound, substitute $\epsilon_0 = \epsilon_1 / (100 R N_t)$, $4R + 1 \le 5R$ (so $6 \cdot 10^4 \cdot 125 = 7.5 \times 10^6$), and $22\ln\beta_g + C_0(N_t) \le 44\ln\beta_g$ (for $\beta_g \ge e^{C_0(N_t)/22}$) to bound the bad-box probability by $\frac{3.3 \times 10^8 N_t^3}{\epsilon_1^2} R^5 \frac{\ln\beta_g}{\beta_g}$. Put $R_{\max} := \bigl\lfloor \bigl(\frac{\epsilon_1^2 \beta_g}{6.6 \times 10^8 N_t^3 \ln\beta_g}\bigr)^{1/5} \bigr\rfloor$. When $R_{\max} \ge \lceil 20/\epsilon_1 \rceil$ (note $\lceil 20/\epsilon_1 \rceil \ge 800 > 96\pi$), set $a\varepsilon := 96\pi / R_{\max} \in (0, 1]$ and $[\lambda_1, \lambda_2] := [\varepsilon/4, 3\varepsilon/4]$. Then $\hat\rho = a\varepsilon/4$, $R = \max(\lceil 96\pi/(a\varepsilon) \rceil, \lceil 20/\epsilon_1 \rceil) = R_{\max}$, and the bad-box probability is at most $1/2$, so (H2) holds with $p_0 = 1/2$. Under (H1), part (a) gives $\mu_0^{\mathrm{ov}}([\varepsilon/4, 3\varepsilon/4]) > 0$, hence $a\lambda_g \le \frac{3}{4} a\varepsilon = 72\pi / R_{\max}$. Since $R_{\max} \ge 1$ implies $R_{\max} \ge \frac{1}{2}\bigl(\frac{\epsilon_1^2 \beta_g}{6.6 \times 10^8 N_t^3 \ln\beta_g}\bigr)^{1/5}$, the stated bound follows. $\square$

**Remark 4.4 (Benchmark and continuum-limit limitation).** For $N_t = 4$, $\epsilon_1 = 1/40$, and $[\varepsilon/4, 3\varepsilon/4]$ with $a\varepsilon = 1/2$, `verify.py` certifies $R = 800$ and that $\beta_g = 10^{30}$ is the smallest admissible power of $10$ (checking $10^5, \dots, 10^{30}$, since $10^4 < \max(16/\epsilon_1^2, (32 N_t)^2) = 25{,}600 < 10^5$) making the upper bound of Theorem 4.3(b) at most $1/2$, giving $\mathbb{P}_{L,m}(\max_{p \in P_{2R}} \|I_3 - U_p\|_{\mathrm{op}} > \epsilon_0) \le [0.22756377 \pm 1.27 \times 10^{-9}] \le 1/2$. Even though $a\varepsilon = 1/2$ lies strictly below the free Matsubara frequency $\pi/N_t = \pi/4$, the required $\beta_g$ is very large, and in the continuum limit $a \to 0$ at fixed physical $T = (a N_t)^{-1}$ and $\varepsilon$, asymptotic freedom gives $\beta_g = O(\ln(1/a))$ whereas $N_t = (aT)^{-1}$ and $R \asymp (a\varepsilon)^{-1}$ grow polynomially in $1/a$. Thus Theorem 4.3(b) does not yield a continuum-limit bound. Note also that Theorem 4.3(a) assumes $S_g$ is finite on all of $SU(3)^E$ (it does not directly cover gauge actions diverging to $+\infty$ at $\|I_3 - U_p\|_{\mathrm{op}} = \epsilon_1$), and the same bound extends to the stereographically projected and $\operatorname{Im} z$ spectra as in Theorem 3.4(b).

---

## 5. Continuum Four-Dimensional Thermal Polyakov-Loop Islands

We now establish the deterministic continuum counterpart of the Polyakov-loop-island mechanism [8, 13, 16] on $S^1_{\beta_T} \times \mathbb{R}^3$ ($\beta_T = 1/T$), together with the exact constrained extrema of the one-loop perturbative, constant-background Gross–Pisarski–Yaffe/Weiss potential [35, 36, 37]. As stressed in Section 1.2, Theorem 5.1 is a PDE spectral theorem for prescribed gauge potentials (distinct from the uniform Dirac eigenvalue upper bounds of [39]), not a probabilistic bound in continuum QCD.

Let $H^1_{\mathrm{ap}}(S^1_{\beta_T} \times \mathbb{R}^3; \mathbb{C}^4 \otimes \mathbb{C}^3)$ be the Sobolev space of $L^2$ spinors $\psi(\tau, \mathbf{x}) = \sum_{k \in \mathbb{Z}} T^{1/2} e^{i\omega_k \tau} \psi_k(\mathbf{x})$ with Matsubara frequencies $\omega_k := (2k+1)\pi T$ such that $\sum_{k \in \mathbb{Z}} \bigl((1 + \omega_k^2)\|\psi_k\|_{L^2}^2 + \|\nabla \psi_k\|_{L^2}^2\bigr) < \infty$. With the coupling $g > 0$ absorbed into Hermitian traceless $3 \times 3$ gauge potentials $A_\mu$ ($D_\mu = \partial_\mu + i A_\mu$, $F_{\mu\nu} = \partial_\mu A_\nu - \partial_\nu A_\mu + i[A_\mu, A_\nu]$, generators normalized by $\operatorname{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$), the Euclidean Dirac operator is $D_A := \sum_{\mu=0}^3 \gamma_\mu (\partial_\mu + i A_\mu)$, its Hermitian counterpart is $H_A := -i D_A = \sum_{\mu=0}^3 \gamma_\mu (-i\partial_\mu + A_\mu)$, and the classical Yang–Mills action is
$$
S_{\mathrm{YM}}(A) := \frac{1}{2 g^2} \int_0^{\beta_T} d\tau \int_{\mathbb{R}^3} d^3 x \sum_{\mu,\nu=0}^3 \operatorname{Tr}(F_{\mu\nu}^2).
$$
For $A_\mu \in L^\infty$, $\sum_\mu \gamma_\mu A_\mu$ is bounded and self-adjoint, so $H_A$ is self-adjoint on $H^1_{\mathrm{ap}}$ by the Kato–Rellich theorem (and likewise on $S^1_{\beta_T} \times \mathbb{T}^3_L$, $\mathbb{T}^3_L := (\mathbb{R}/L\mathbb{Z})^3$).

### Theorem 5.1 (Deterministic continuum Polyakov-loop-island eigenvalues and action)

Fix $T > 0$, $0 < \lambda_1 < \lambda_2 < \pi T$, and $0 < R < R_2$. Let $H_c$ be either $H_8 := \operatorname{diag}(1, -1/2, -1/2)$ or $H_3 := \operatorname{diag}(1, -1, 0)$. For any $\chi \in C_c^\infty(B_{R_2})$ satisfying $0 \le \chi \le 1$ and $\chi \equiv 1$ on $\overline{B_R}$ (where $B_r := \{\mathbf{x} \in \mathbb{R}^3 : |\mathbf{x}| < r\}$), define the static $SU(3)$ gauge potential
$$
A_0(\tau, \mathbf{x}) := -(\pi T - \lambda_1)\chi(\mathbf{x}) H_c, \qquad A_j(\tau, \mathbf{x}) := 0 \quad (j = 1, 2, 3).
$$
Then:
1. **Topology, essential spectrum, and exact inner gap.** The topological charge density $\epsilon_{\mu\nu\rho\sigma} \operatorname{Tr}(F_{\mu\nu} F_{\rho\sigma})$ vanishes identically ($Q = 0$), $\sigma_{\mathrm{ess}}(H_A) = (-\infty, -\pi T] \cup [\pi T, \infty)$, and $\sigma(H_A) \cap (-\lambda_1, \lambda_1) = \emptyset$ (in particular, $H_A$ has no zero modes) for every $R > 0$ and every such $\chi$.
2. **Discrete positive eigenvalues.** If $R \ge \pi / \sqrt{\lambda_2^2 - \lambda_1^2}$, then $H_A$ has at least $2$ (for $H_c = H_8$) or at least $4$ (for $H_c = H_3$) discrete positive eigenvalues, counting multiplicity, in $\bigl[\lambda_1, \sqrt{\lambda_1^2 + \pi^2 / R^2}\bigr] \subset [\lambda_1, \lambda_2]$.
3. **Sharp classical Yang–Mills action.** Among all traceless Hermitian $3 \times 3$ matrices having $1$ as an eigenvalue, $\operatorname{Tr}(H_c^2) \ge 3/2$, with equality if and only if $H_c$ is unitarily conjugate to $H_8$ (while $\operatorname{Tr}(H_3^2) = 2$). Taking the infimum over all $\chi \in C_c^\infty(B_{R_2})$ with $0 \le \chi \le 1$ and $\chi \equiv 1$ on $\overline{B_R}$,
   $$
   \inf_\chi S_{\mathrm{YM}}(A) = \frac{4\pi \operatorname{Tr}(H_c^2) (\pi T - \lambda_1)^2}{g^2 T} \frac{R R_2}{R_2 - R},
   $$
   which for $H_8$ equals $\frac{6\pi (\pi T - \lambda_1)^2}{g^2 T} \frac{R R_2}{R_2 - R}$ (approaching $\frac{6\pi (\pi T - \lambda_1)^2 R}{g^2 T}$ as $R_2 \to \infty$; for $H_3$, $6\pi$ becomes $8\pi$). In particular, for $R_2 = 2R$ and $H_c = H_8$, there exists an explicit mollified $\chi \in C_c^\infty(B_{2R})$ with $S_{\mathrm{YM}}(A) \le \frac{105\pi}{4} \frac{(\pi T - \lambda_1)^2 R}{g^2 T}$.
4. **Local $L^\infty$ stability.** For any $0 < \lambda_1 < \lambda_2 < \infty$, set $\lambda_0 := (\lambda_1 + \lambda_2)/2$, $\rho := (\lambda_2 - \lambda_1)/2$, $A_0^{(0)} := -(\pi T - \lambda_0) H_c$, and $A_j^{(0)} := 0$. Let $\tilde A_\mu \in L^\infty$ be any Hermitian $3 \times 3$ gauge potential on $S^1_{\beta_T} \times \mathbb{R}^3$ or on $S^1_{\beta_T} \times \mathbb{T}^3_L$ ($L > 2R$) satisfying $\operatorname{ess\,sup}_{S^1_{\beta_T} \times B_R} \sum_{\mu=0}^3 \|\tilde A_\mu - A_\mu^{(0)}\|_{\mathrm{op}} \le \eta$ (with no restriction on $\tilde A$ outside $B_R$). If $\frac{\pi}{R} + \eta < \rho$, then $\dim \operatorname{ran} \mathbf{1}_{[\lambda_1, \lambda_2]}(H_{\tilde A}) \ge 2$ for $H_8$ and $\ge 4$ for $H_3$.

*Proof.* (1) Since $A_j = 0$ and $A_0$ is static and diagonal, $F_{jk} = 0$ and $F_{j0} = -F_{0j} = \partial_j A_0$, so every term of $\epsilon_{\mu\nu\rho\sigma} F_{\mu\nu} F_{\rho\sigma}$ contains a vanishing spatial component $F_{jk}$ and $Q = 0$. For the free operator $H_0$, Fourier transformation gives $H_0(k, \mathbf{p})^2 = (\omega_k^2 + |\mathbf{p}|^2) I_{12}$ and $\operatorname{Tr} H_0(k, \mathbf{p}) = 0$, so $\sigma(H_0) = \sigma_{\mathrm{ess}}(H_0) = (-\infty, -\pi T] \cup [\pi T, \infty)$ and $\|(H_0 + iI)\psi\|_{L^2}^2 = \|\psi\|_{L^2}^2 + \|\partial_\tau \psi\|_{L^2}^2 + \|\nabla \psi\|_{L^2}^2$. Thus $(H_0 + iI)^{-1}$ maps $L^2$ boundedly into $H^1_{\mathrm{ap}}$. Because $\gamma_0 A_0$ is smooth and supported in $S^1_{\beta_T} \times B_{R_2}$ (and $S^1_{\beta_T} \times \overline{B_{R_2}}$ is compact), the Rellich–Kondrachov theorem implies that $(\gamma_0 A_0)(H_0 + iI)^{-1}$ is compact on $L^2$. Hence $(H_A + iI)^{-1} - (H_0 + iI)^{-1} = -(H_A + iI)^{-1}(\gamma_0 A_0)(H_0 + iI)^{-1}$ is compact, and Weyl's essential spectrum theorem yields $\sigma_{\mathrm{ess}}(H_A) = \sigma_{\mathrm{ess}}(H_0)$.

Next, $H_A$ decomposes as an orthogonal direct sum over Matsubara modes $k \in \mathbb{Z}$ and colors $a \in \{1, 2, 3\}$ (with $H_c = \operatorname{diag}(h_1, h_2, h_3)$, $|h_a| \le 1$) of $H_{A,k}^{(a)} := m_k^{(a)}(\mathbf{x}) \gamma_0 - i \sum_{j=1}^3 \gamma_j \partial_j$ on $H^1(\mathbb{R}^3; \mathbb{C}^4)$, where $m_k^{(a)}(\mathbf{x}) := (2k+1)\pi T - h_a (\pi T - \lambda_1)\chi(\mathbf{x})$. Because $|h_a| \le 1$, $\chi \in [0, 1]$, and $0 < \pi T - \lambda_1 < \pi T$, we have $m_k^{(a)}(\mathbf{x}) \ge \pi T - (\pi T - \lambda_1) = \lambda_1$ for all $k \ge 0$, and $m_k^{(a)}(\mathbf{x}) \le -\pi T + (\pi T - \lambda_1) = -\lambda_1$ for all $k \le -1$. In particular, $m_k^{(a)}$ has constant sign on $\mathbb{R}^3$. For any $\varphi \in H^1(\mathbb{R}^3; \mathbb{C}^4)$, write $\gamma_0 H_{A,k}^{(a)} \varphi = m_k^{(a)} \varphi + K \varphi$ with $K := \sum_{j=1}^3 (\gamma_0 \gamma_j)(-i\partial_j)$. Since $(\gamma_0 \gamma_j)^\dagger = \gamma_j \gamma_0 = -\gamma_0 \gamma_j$ and $-i\partial_j$ is symmetric on $H^1(\mathbb{R}^3)$, we have $\langle \varphi, K \varphi \rangle = -\overline{\langle \varphi, K \varphi \rangle}$, so $\operatorname{Re}\langle \varphi, K \varphi \rangle = 0$. Therefore,
$$
\|H_{A,k}^{(a)} \varphi\|_{L^2} \|\varphi\|_{L^2} \ge \bigl|\operatorname{Re}\langle \varphi, \gamma_0 H_{A,k}^{(a)} \varphi \rangle\bigr| = \left|\int_{\mathbb{R}^3} m_k^{(a)}(\mathbf{x}) |\varphi(\mathbf{x})|^2 \, d^3 x\right| = \int_{\mathbb{R}^3} |m_k^{(a)}(\mathbf{x})| |\varphi(\mathbf{x})|^2 \, d^3 x \ge \lambda_1 \|\varphi\|_{L^2}^2.
$$
Summing squares over $(k, a)$ gives $\|H_A \psi\|_{L^2} \ge \lambda_1 \|\psi\|_{L^2}$ for all $\psi \in H^1_{\mathrm{ap}}$, so $\sigma(H_A) \cap (-\lambda_1, \lambda_1) = \emptyset$.

(2) Define $f(\mathbf{x}) := \frac{\sin(\pi |\mathbf{x}| / R)}{\sqrt{2\pi R} \, |\mathbf{x}|}$ for $0 < |\mathbf{x}| < R$, $f(\mathbf{0}) := \frac{\pi}{\sqrt{2\pi} R^{3/2}}$, and $f(\mathbf{x}) := 0$ for $|\mathbf{x}| \ge R$. Since $f$ is smooth on $\overline{B_R}$ and vanishes on $\partial B_R$, $f \in H^1_0(B_R) \subset H^1(\mathbb{R}^3)$. Direct integration (verified in `verify.py`) gives
$$
\int_{\mathbb{R}^3} |f|^2 \, d^3 x = \frac{2}{R} \int_0^R \sin^2\!\left(\frac{\pi r}{R}\right) dr = 1, \qquad
\int_{\mathbb{R}^3} |\nabla f|^2 \, d^3 x = 4\pi \int_0^R r^2 f'(r)^2 \, dr = \frac{\pi^2}{R^2}.
$$
Consider the $4$-dimensional subspace $\mathcal{V}_1 := \{T^{1/2} e^{i\pi T \tau} f(\mathbf{x}) \xi \otimes e_1 : \xi \in \mathbb{C}^4\} \subset H^1_{\mathrm{ap}}$. Because $m_0^{(1)} = \lambda_1$ on $B_R$ and $f = 0$ outside $B_R$, we have $H_A \psi = (\lambda_1 \gamma_0 - i\sum_j \gamma_j \partial_j)\psi$ a.e. for every $\psi \in \mathcal{V}_1$. By Plancherel's theorem and $(\lambda_1 \gamma_0 + \sum_j p_j \gamma_j)^2 = (\lambda_1^2 + |\mathbf{p}|^2) I_4$,
$$
\|H_A \psi\|_{L^2}^2 = \left(\lambda_1^2 + \frac{\pi^2}{R^2}\right) \|\psi\|_{L^2}^2 =: \Lambda^2 \|\psi\|_{L^2}^2.
$$
For $H_c = H_3$, also set $\mathcal{V}_2 := \{T^{1/2} e^{-i\pi T \tau} f(\mathbf{x}) \xi \otimes e_2 : \xi \in \mathbb{C}^4\} \perp \mathcal{V}_1$; since $h_2 = -1$, $m_{-1}^{(2)} = -\pi T + (\pi T - \lambda_1) = -\lambda_1$ on $B_R$, giving the same identity on the $8$-dimensional subspace $\mathcal{V}_1 \oplus \mathcal{V}_2$ (as $H_A \mathcal{V}_1 \perp H_A \mathcal{V}_2$). Put $\mathcal{V} := \mathcal{V}_1$ ($H_8$, $\dim\mathcal{V} = 4$) or $\mathcal{V}_1 \oplus \mathcal{V}_2$ ($H_3$, $\dim\mathcal{V} = 8$). Since $\Lambda \le \lambda_2 < \pi T = (\inf \sigma_{\mathrm{ess}}(H_A^2))^{1/2}$, the spectral projection $P := \mathbf{1}_{[0, \Lambda^2]}(H_A^2)$ has finite rank; if $\dim \operatorname{ran} P < \dim\mathcal{V}$, there would exist a unit $\psi \in \mathcal{V} \cap \ker P$, giving $\|H_A \psi\|_{L^2}^2 = \int_{(\Lambda^2, \infty)} t \, d\langle \psi, E_{H_A^2}(t)\psi \rangle > \Lambda^2$, a contradiction. By part (1), $\operatorname{ran} P = \operatorname{ran} \mathbf{1}_{[-\Lambda, -\lambda_1]}(H_A) \oplus \operatorname{ran} \mathbf{1}_{[\lambda_1, \Lambda]}(H_A)$. Since $\gamma_5$ is unitary and anticommutes with $H_A$, it maps $\operatorname{ran} \mathbf{1}_{[\lambda_1, \Lambda]}(H_A)$ isomorphically onto $\operatorname{ran} \mathbf{1}_{[-\Lambda, -\lambda_1]}(H_A)$, so $\dim \operatorname{ran} \mathbf{1}_{[\lambda_1, \Lambda]}(H_A) = \frac{1}{2} \dim \operatorname{ran} P \ge \frac{1}{2} \dim\mathcal{V}$ ($2$ for $H_8$, $4$ for $H_3$). Because $[\lambda_1, \Lambda] \cap \sigma_{\mathrm{ess}}(H_A) = \emptyset$, all of these are discrete eigenvalues.

(3) A traceless Hermitian $3 \times 3$ matrix with eigenvalue $1$ has remaining eigenvalues $a_2$ and $-1 - a_2$, so $\operatorname{Tr}(H_c^2) = 1 + a_2^2 + (-1 - a_2)^2 = \frac{3}{2} + 2(a_2 + \frac{1}{2})^2 \ge \frac{3}{2}$, with equality iff $a_2 = -1/2$. Next, $\sum_{\mu,\nu} \operatorname{Tr}(F_{\mu\nu}^2) = 2 (\pi T - \lambda_1)^2 \operatorname{Tr}(H_c^2) |\nabla \chi|^2$, so integrating over $\tau \in [0, 1/T]$ gives $S_{\mathrm{YM}}(A) = \frac{(\pi T - \lambda_1)^2 \operatorname{Tr}(H_c^2)}{g^2 T} \int_{\mathbb{R}^3} |\nabla \chi|^2 \, d^3 x$. For any admissible $\chi$ and every $\hat\omega \in S^2$, Cauchy–Schwarz gives
$$
1 = \bigl(\chi(R\hat\omega) - \chi(R_2\hat\omega)\bigr)^2 = \left(\int_R^{R_2} \partial_r \chi(r\hat\omega) \, dr\right)^2 \le \left(\int_R^{R_2} |\nabla \chi(r\hat\omega)|^2 r^2 \, dr\right) \left(\int_R^{R_2} \frac{dr}{r^2}\right) = \frac{R_2 - R}{R R_2} \int_R^{R_2} |\nabla \chi|^2 r^2 \, dr.
$$
Integrating over $S^2$ yields $\int_{\mathbb{R}^3} |\nabla \chi|^2 \, d^3 x \ge 4\pi \frac{R R_2}{R_2 - R}$. Conversely, for any $R < R_a < R_b < R_2$, define the Lipschitz harmonic profile $\chi_{R_a, R_b}(\mathbf{x}) := 1$ for $r \le R_a$, $\frac{R_a(R_b - r)}{r(R_b - R_a)}$ for $R_a < r < R_b$, and $0$ for $r \ge R_b$, which satisfies $\int_{\mathbb{R}^3} |\nabla \chi_{R_a, R_b}|^2 \, d^3 x = 4\pi \frac{R_a R_b}{R_b - R_a}$. Convolving with a nonnegative smooth mollifier $\varrho_\delta \in C_c^\infty(B_\delta)$ ($\int \varrho_\delta = 1$) of radius $0 < \delta < \min(R_a - R, R_2 - R_b)$ produces $\chi := \chi_{R_a, R_b} * \varrho_\delta \in C_c^\infty(B_{R_2})$ with $0 \le \chi \le 1$, $\chi \equiv 1$ on $\overline{B_R}$, and, by Young's inequality, $\|\nabla \chi\|_{L^2} = \|(\nabla \chi_{R_a, R_b}) * \varrho_\delta\|_{L^2} \le \|\nabla \chi_{R_a, R_b}\|_{L^2}$. Sending $R_a \downarrow R$ and $R_b \uparrow R_2$ attains the infimum. For $R_2 = 2R$, taking $R_a = 5R/4$, $R_b = 7R/4$, and $\delta = R/8$ gives $\int |\nabla \chi|^2 \le 4\pi \frac{(5/4)(7/4)}{1/2} R = \frac{35\pi}{2} R$, and multiplying by $\operatorname{Tr}(H_8^2) = 3/2$ yields $\frac{105\pi}{4}$.

(4) Let $\mathcal{W}_1 := \{T^{1/2} e^{i\pi T \tau} f(\mathbf{x}) \xi \otimes e_1 : \gamma_0 \xi = \xi\}$ ($\dim = 2$) and, for $H_3$, $\mathcal{W}_2 := \{T^{1/2} e^{-i\pi T \tau} f(\mathbf{x}) \xi \otimes e_2 : \gamma_0 \xi = -\xi\}$ ($\dim = 2$, orthogonal to $\mathcal{W}_1$). Since $L > 2R$, $B_R$ embeds isometrically in $\mathbb{T}^3_L$. For every $\psi \in \mathcal{W}$ ($\mathcal{W} = \mathcal{W}_1$ for $H_8$, $\mathcal{W}_1 \oplus \mathcal{W}_2$ for $H_3$), $(H_{A^{(0)}} - \lambda_0 I)\psi = -i \sum_{j=1}^3 \gamma_j \partial_j \psi$ has norm $\frac{\pi}{R}\|\psi\|_{L^2}$ (since $\mathcal{W}_1, \mathcal{W}_2$ have orthogonal colors), and $\|(H_{\tilde A} - H_{A^{(0)}})\psi\|_{L^2} \le \eta \|\psi\|_{L^2}$ because $\operatorname{supp}\psi \subset S^1_{\beta_T} \times \overline{B_R}$. Thus $\|(H_{\tilde A} - \lambda_0 I)\psi\|_{L^2} \le (\frac{\pi}{R} + \eta)\|\psi\|_{L^2} < \rho \|\psi\|_{L^2}$ for all nonzero $\psi \in \mathcal{W}$. Hence $\mathbf{1}_{[\lambda_1, \lambda_2]}(H_{\tilde A})$ is injective on $\mathcal{W}$ (any nonzero $\psi$ in its kernel would satisfy $\|(H_{\tilde A} - \lambda_0 I)\psi\|_{L^2} \ge \rho \|\psi\|_{L^2}$), proving $\dim \operatorname{ran} \mathbf{1}_{[\lambda_1, \lambda_2]}(H_{\tilde A}) \ge \dim \mathcal{W}$. $\square$

### Proposition 5.2 (One-loop perturbative GPY/Weiss potential on the $-1 \in \sigma(P)$ locus)

Consider the one-loop perturbative, constant-$A_0$, massless ($m = 0$) thermal effective potential for $N_c = 3$ gluons and $N_f = 2$ fundamental Dirac quarks as a function of the Polyakov loop $P = e^{i\beta_T A_0} \in SU(3)$ with eigenvalues $e^{2\pi i q_1}, e^{2\pi i q_2}, e^{2\pi i q_3}$ ($q_1 + q_2 + q_3 \in \mathbb{Z}$), defined by the standard thermal free-energy sum (two transverse bosonic polarizations per adjoint mode, four physical (two spin times particle/antiparticle) fermionic degrees of freedom per flavor and color with antiperiodic shift $1/2$):
$$
V_{\mathrm{1\text{-}loop}}(P) := 2 \sum_{a, b = 1}^3 V_B(q_a - q_b) - 2 V_B(0) - 4 N_f \sum_{a=1}^3 V_B(q_a + \tfrac{1}{2}), \qquad V_B(q) := T \int_{\mathbb{R}^3} \frac{d^3 p}{(2\pi)^3} \ln\bigl|1 - e^{-\beta_T |\mathbf{p}| + 2\pi i q}\bigr|.
$$
Set $\tilde B_4(x) := x^2 (1 - x)^2$ and $\{q\} := q - \lfloor q \rfloor \in [0, 1)$. Then $V_B(q) = \frac{\pi^2 T^4}{3}\bigl(\tilde B_4(\{q\}) - \frac{1}{30}\bigr)$, and $\Delta V_{\mathrm{1\text{-}loop}}(P) := V_{\mathrm{1\text{-}loop}}(P) - V_{\mathrm{1\text{-}loop}}(I_3)$ satisfies $\Delta V_{\mathrm{1\text{-}loop}}(P) \ge 0$ on $SU(3)$ and, for $N_f = 2$,
$$
\Delta V_{\mathrm{1\text{-}loop}}(P) = \frac{4\pi^2 T^4}{3} \sum_{1 \le a < b \le 3} \tilde B_4(\{q_a - q_b\}) + \frac{8\pi^2 T^4}{3} \sum_{a=1}^3 \left(\frac{1}{16} - \tilde B_4(\{q_a + \tfrac{1}{2}\})\right).
$$
On the Matsubara-canceling locus $\mathcal{L}_{-1} := \{P \in SU(3) : -1 \in \sigma(P)\}$,
$$
\frac{13}{32} \pi^2 T^4 \le \Delta V_{\mathrm{1\text{-}loop}}(P) \le \frac{1}{2} \pi^2 T^4.
$$
The minimum $\frac{13}{32}\pi^2 T^4$ is attained precisely on the two conjugacy classes of $\operatorname{diag}(-1, -i, -i)$ and $\operatorname{diag}(-1, i, i)$ (corresponding to $P = e^{\pm i\pi H_8}$), and the maximum $\frac{1}{2}\pi^2 T^4$ is attained precisely on the conjugacy class of $\operatorname{diag}(-1, -1, 1)$ (corresponding to $P = e^{i\pi H_3}$).

*Proof.* For $p = |\mathbf{p}| > 0$, $\ln|1 - e^{-\beta_T p + 2\pi i q}| = -\sum_{n=1}^\infty \frac{1}{n} e^{-n\beta_T p} \cos(2\pi n q)$. Since $\sum_{n=1}^\infty \frac{1}{n} \int_0^\infty p^2 e^{-n\beta_T p} dp = 2 T^3 \sum_{n=1}^\infty n^{-4} < \infty$, Fubini's theorem gives
$$
V_B(q) = -\frac{T}{2\pi^2} \sum_{n=1}^\infty \frac{\cos(2\pi n q)}{n} \cdot \frac{2 T^3}{n^3} = -\frac{T^4}{\pi^2} \sum_{n=1}^\infty \frac{\cos(2\pi n q)}{n^4}.
$$
The $1$-periodic continuous function $B_4(x) := x^2(1-x)^2 - \frac{1}{30}$ ($x \in [0, 1]$) has $\int_0^1 B_4(x) \, dx = 0$, $2 \int_0^1 B_4(x) \sin(2\pi n x) \, dx = 0$, and $2 \int_0^1 B_4(x) \cos(2\pi n x) \, dx = -\frac{3}{\pi^4 n^4}$ for all $n \ge 1$ (by fourfold integration by parts; verified in `verify.py`). Since the Fourier series converges uniformly, $B_4(\{q\}) = -\frac{3}{\pi^4} \sum_{n=1}^\infty n^{-4} \cos(2\pi n q)$, so $V_B(q) = \frac{\pi^2 T^4}{3} B_4(\{q\})$. Using $\tilde B_4(\{-x\}) = \tilde B_4(\{x\})$, $\tilde B_4(0) = 0$, $\tilde B_4(1/2) = 1/16$, and $0 \le \tilde B_4(x) \le 1/16$ on $[0, 1]$ gives the formula for $\Delta V_{\mathrm{1\text{-}loop}}(P)$ and its nonnegativity. (For $q = (u, -u, 0)$ with small $u \in (0, 1/4)$, writing $A_0 = A_0^{(3)} T^3$ with $T^3 = \frac{1}{2}\operatorname{diag}(1, -1, 0)$ and $A_0^{(3)} = 4\pi T u$, we have $\Delta V_{\mathrm{1\text{-}loop}} = (8 + \frac{8}{3})\pi^2 T^4 u^2 + O(u^3) = \frac{1}{2} m_D^2 (A_0^{(3)} / g)^2 + O(u^3)$ with $m_D^2 / (g^2 T^2) = \frac{4}{3} = \frac{N_c}{3} + \frac{N_f}{6}$, matching the standard Debye mass.)

If $P \in \mathcal{L}_{-1}$, up to permutation $q_1 = 1/2$ and $q_2 + q_3 \equiv -1/2 \pmod 1$, so we may write $q_2 = -1/4 + y$, $q_3 = -1/4 - y$ with $y \in \mathbb{R}$. Shifting $y \mapsto y + 1$ preserves $P$ and $y \mapsto -y$ swaps $q_2, q_3$, so it suffices to consider $y \in [0, 1/2]$. Write $v(y) := \Delta V_{\mathrm{1\text{-}loop}}(P) / (\pi^2 T^4)$. For $y \in [0, 1/4]$, $q_1 - q_2 = \frac{3}{4} - y \in [\frac{1}{2}, \frac{3}{4}]$, $q_1 - q_3 = \frac{3}{4} + y \in [\frac{3}{4}, 1]$, $q_2 - q_3 = 2y \in [0, \frac{1}{2}]$, $\{q_1 + \frac{1}{2}\} = 0$, $q_2 + \frac{1}{2} = \frac{1}{4} + y \in [\frac{1}{4}, \frac{1}{2}]$, and $q_3 + \frac{1}{2} = \frac{1}{4} - y \in [0, \frac{1}{4}]$ (noting $\tilde B_4(1) = \tilde B_4(0) = 0$). Expanding gives (verified symbolically in `verify.py`)
$$
v(y) = \frac{13}{32} + \frac{17}{3} y^2 - \frac{64}{3} y^3 + \frac{56}{3} y^4, \qquad v'(y) = \frac{2}{3} y (4y - 1)(28y - 17), \qquad y \in [0, \tfrac{1}{4}].
$$
For every $y \in (0, 1/4)$, $y > 0$, $4y - 1 < 0$, and $28y - 17 < 0$, so $v'(y) > 0$ strictly. Thus $v$ increases strictly from $v(0) = \frac{13}{32}$ to $v(1/4) = \frac{1}{2}$ on $[0, 1/4]$. For $y \in [1/4, 1/2]$, replacing $y$ by $\frac{1}{2} - y$ conjugates $P$ to $P^\dagger$ (specifically, $\{q_1 - q_3\} = y - \frac{1}{4} \in [0, \frac{1}{4}]$, $\{q_3 + \frac{1}{2}\} = \frac{5}{4} - y$ on $(1/4, 1/2]$ with $\{q_3 + \frac{1}{2}\} = 0$ at $y = 1/4$, and $\{q_2 - q_3\} = 2y$ on $[1/4, 1/2)$ with $\{q_2 - q_3\} = 0$ at $y = 1/2$, where $\tilde B_4(1) = \tilde B_4(0) = 0$ at both endpoints), giving $v(y) = v(\frac{1}{2} - y)$ identically. Hence $v$ attains its minimum $\frac{13}{32}$ precisely at $y = 0$ ($P = \operatorname{diag}(-1, -i, -i)$) and $y = 1/2$ ($P = \operatorname{diag}(-1, i, i)$), and its unique maximum $\frac{1}{2}$ at $y = 1/4$ ($P = \operatorname{diag}(-1, 1, -1)$). $\square$

**Remark 5.3 (Heuristic continuum Lifshitz-tail scaling; not a theorem).** While the classical action of an $H_8$ island of radius $R \sim \pi / \varepsilon$ scales only linearly as $S_{\mathrm{YM}} \sim \frac{6\pi^3}{g^2} R T$, in a thermal bath the one-loop potential adds a volume free-energy cost $\beta_T \cdot \frac{4\pi}{3} R^3 \cdot \frac{13}{32}\pi^2 T^4 = \frac{13\pi^3}{24} (RT)^3$; at $R = \pi/\varepsilon$ this equals $\frac{13\pi^6}{24} (T/\varepsilon)^3$, where `verify.py` certifies $\frac{13\pi^6}{24} = [520.7524799 \pm 4.68 \times 10^{-8}]$. This heuristically suggests a finite, $a$-independent Lifshitz-like suppression $\exp(-c (T/\varepsilon)^3)$ at weak coupling, explaining why the lattice-volume exponent $(a^4 T \varepsilon^3)^{-1}$ in Theorem 3.1 is far from sharp (it freezes UV fluctuations on all $K$ links inside the island rather than only the macroscopic holonomy). However, Proposition 5.2 omits $O(g^2 T^4)$ higher-loop, spatial-gradient, and nonperturbative corrections, and converting this heuristic into a rigorous continuum bound remains completely open.

---

## 6. Interacting $N_f = 2$ Hard-Core Caloron–Anticaloron Zero-Mode-Zone Model

A second physical source of near-zero Dirac modes above $T_c$ is the overlap of Harrington–Shepard caloron and anticaloron zero modes [33], which decays exponentially as $e^{-\pi T r}$ at large spatial separation $r$ [3, Eqs. (303), (326)–(327)]. In [19], Kovács introduced and numerically simulated a 3D grand-canonical random matrix model (RMM) of the zero-mode zone (ZMZ) with $w_{kl} = i A e^{-\pi T r_{kl}}$ (see also [27, Eq. (87)]). Here we prove rigorous $L \to \infty$ then $m \to 0^+$ bounds for a **truncated, phenomenological** hard-core generalization of that $N_f = 2$ ensemble, allowing arbitrary power-law prefactor $(r/r_0)^{-\gamma}$ ($\gamma \ge 0$, covering both $\gamma = 0$ and $\gamma = 1$) and internal collective coordinates (color orientation and Euclidean time offset). This model omits bulk Dirac modes, classical gauge interactions outside the hard core, and caloron-size fluctuations; it is not a proof for continuum QCD.

### Lemma 6.1 (One- and two-particle Schur-complement identities)

For integers $n_I, n_A \ge 0$, a matrix $W_0 \in \mathbb{C}^{n_I \times n_A}$, and $m > 0$, define the skew-Hermitian chiral matrix $D(W_0) := \begin{pmatrix} 0 & i W_0 \\ i W_0^\dagger & 0 \end{pmatrix}$ (with $\det(D(W_0) + m I) := 1$ if $n_I = n_A = 0$), $G_I := (m^2 I_{n_I} + W_0 W_0^\dagger)^{-1}$, and $G_A := (m^2 I_{n_A} + W_0^\dagger W_0)^{-1}$ (empty quadratic forms are $0$). Then $\det(D(W_0) + m I) > 0$, and:
1. **One-particle insertion.** For $u \in \mathbb{C}^{n_I}$, let $W_1 := \begin{pmatrix} W_0 & u \end{pmatrix} \in \mathbb{C}^{n_I \times (n_A + 1)}$, $G_{A,1} := (m^2 I_{n_A + 1} + W_1^\dagger W_1)^{-1}$, $\ell := n_A + 1$, and $s := m^2 (1 + u^\dagger G_I u)$. Then $m^2 \le s \le m^2 + \|u\|_2^2$,
   $$
   \frac{\det(D(W_1) + m I)}{\det(D(W_0) + m I)} = \frac{s}{m}, \qquad (G_{A,1})_{\ell\ell} = \frac{1}{s},
   $$
   $$
   (G_{A,1})_{\ell\ell} \left(\frac{s}{m}\right)^2 = 1 + u^\dagger G_I u, \qquad m^2 (G_{A,1}^2)_{\ell\ell} \left(\frac{s}{m}\right)^2 \ge m^2 (G_{A,1})_{\ell\ell}^2 \left(\frac{s}{m}\right)^2 = 1.
   $$
   The symmetric identities hold when appending a row $v^\dagger$ ($v \in \mathbb{C}^{n_A}$) to $W_0$, replacing $(u, G_I, G_{A,1})$ by $(v, G_A, G_{I,1})$.
2. **Two-particle insertion.** For $u \in \mathbb{C}^{n_I}$, $v \in \mathbb{C}^{n_A}$, and $w \in \mathbb{C}$, let $W_{\mathrm{new}} := \begin{pmatrix} W_0 & u \\ v^\dagger & w \end{pmatrix}$ and $\zeta := v^\dagger W_0^\dagger G_I u$. Then
   $$
   \frac{\det(D(W_{\mathrm{new}}) + m I)}{\det(D(W_0) + m I)} = m^2 (1 + v^\dagger G_A v)(1 + u^\dagger G_I u) + |w - \zeta|^2, \qquad |\zeta| \le (v^\dagger G_A v)^{1/2} \|u\|_2.
   $$

*Proof.* Taking the Schur complement of $m I_{n_A}$ in $D(W_0) + m I$ yields $\det(D(W_0) + m I) = m^{n_A - n_I} \det(m^2 I_{n_I} + W_0 W_0^\dagger) > 0$ (also valid when $n_I = 0$ or $n_A = 0$). Note the intertwining identity $G_A W_0^\dagger = W_0^\dagger G_I$, since $(m^2 I_{n_A} + W_0^\dagger W_0) W_0^\dagger = W_0^\dagger (m^2 I_{n_I} + W_0 W_0^\dagger)$.

(1) Since $0 \le m^2 G_I \le I_{n_I}$, we have $m^2 \le s \le m^2 + \|u\|_2^2$. Since $W_1 W_1^\dagger = W_0 W_0^\dagger + u u^\dagger$, the matrix determinant lemma gives
$$
\frac{\det(D(W_1) + m I)}{\det(D(W_0) + m I)} = m \det(I_{n_I} + G_I u u^\dagger) = m(1 + u^\dagger G_I u) = \frac{s}{m}.
$$
In $m^2 I_{n_A + 1} + W_1^\dagger W_1 = \begin{pmatrix} G_A^{-1} & W_0^\dagger u \\ u^\dagger W_0 & m^2 + u^\dagger u \end{pmatrix}$, the Schur complement of $G_A^{-1}$ is $m^2 + u^\dagger u - u^\dagger W_0 G_A W_0^\dagger u = m^2 + u^\dagger (I_{n_I} - W_0 W_0^\dagger G_I) u = m^2 + m^2 u^\dagger G_I u = s$, so block inversion yields $(G_{A,1})_{\ell\ell} = s^{-1}$. The remaining two relations are immediate, using $(G_{A,1}^2)_{\ell\ell} = \sum_{k=1}^{n_A + 1} |(G_{A,1})_{\ell k}|^2 \ge (G_{A,1})_{\ell\ell}^2$ by Hermiticity of $G_{A,1}$. Replacing $W_0$ by $W_0^\dagger$ gives the row-insertion case.

(2) Permuting the two new indices to the last two positions (a symmetric permutation, preserving the determinant) writes $D(W_{\mathrm{new}}) + m I = \begin{pmatrix} D(W_0) + m I & B \\ C & D_2 \end{pmatrix}$ with $B = \begin{pmatrix} 0 & iu \\ iv & 0 \end{pmatrix}$, $C = \begin{pmatrix} 0 & i v^\dagger \\ i u^\dagger & 0 \end{pmatrix}$, and $D_2 = \begin{pmatrix} m & iw \\ i\bar w & m \end{pmatrix}$. Direct multiplication verifies $(D(W_0) + m I)^{-1} = \begin{pmatrix} m G_I & -i W_0 G_A \\ -i W_0^\dagger G_I & m G_A \end{pmatrix}$, so (using $u^\dagger W_0 G_A v = \overline{v^\dagger G_A W_0^\dagger u} = \bar\zeta$)
$$
D_2 - C (D(W_0) + m I)^{-1} B = \begin{pmatrix} m(1 + v^\dagger G_A v) & i(w - \zeta) \\ i(\bar w - \bar\zeta) & m(1 + u^\dagger G_I u) \end{pmatrix},
$$
whose determinant equals $m^2(1 + v^\dagger G_A v)(1 + u^\dagger G_I u) + |w - \zeta|^2$. Finally, $\zeta = (G_A^{1/2} v)^\dagger (G_A^{1/2} W_0^\dagger) u$, and $(G_A^{1/2} W_0^\dagger)(W_0 G_A^{1/2}) = W_0^\dagger W_0 (m^2 I_{n_A} + W_0^\dagger W_0)^{-1} \le I_{n_A}$, so $\|G_A^{1/2} W_0^\dagger\|_{\mathrm{op}} \le 1$ and $|\zeta| \le (v^\dagger G_A v)^{1/2} \|u\|_2$. $\square$

### Theorem 6.2 (Rigorous bounds and absence of a gap in the hard-core $N_f = 2$ ZMZ model)

Fix $T > 0$, $r_0 > 0$, $A > 0$, $\kappa > 0$ (e.g., $\kappa = \pi T$), $\gamma \ge 0$, $\alpha_0 \in (0, 1]$, $q_0 \in (0, 1]$, and a probability space $(\Xi, \nu)$ of internal variables. On the 3-torus $\Lambda_3 := (\mathbb{R}/L\mathbb{Z})^3$ ($L > 2 r_0$, torus distance $d_L$, four-volume $V_4 := L^3 / T$), let $w : \Lambda_3 \times \Lambda_3 \times \Xi \times \Xi \to \mathbb{C}$ be measurable such that $|w(x, \bar x; \xi, \bar\xi)| \le A e^{-\kappa d_L(x, \bar x)}$ whenever $d_L(x, \bar x) \ge r_0$, and whenever $r_0 \le d_L(x, \bar x) < L/2$ (with unique shortest displacement $\mathbf{r} \in (-L/2, L/2)^3$ from $x$ to $\bar x$, $r = |\mathbf{r}|$, $\hat{\mathbf{r}} = \mathbf{r}/r$),
$$
w(x, \bar x; \xi, \bar\xi) = \alpha(\hat{\mathbf{r}}, \xi, \bar\xi) \, \phi(r), \qquad \phi(r) := A (r/r_0)^{-\gamma} e^{-\kappa r},
$$
where $|\alpha| \le 1$ and $(\nu \otimes \nu)(\{(\xi, \bar\xi) : |\alpha(\hat{\mathbf{r}}, \xi, \bar\xi)| \ge \alpha_0\}) \ge q_0$ for every $\hat{\mathbf{r}} \in S^2$. For $z > 0$ and $m > 0$, define the $N_f = 2$ grand-canonical hard-core ensemble
$$
Z_{L,m} := \sum_{n_I, n_A \ge 0} \frac{z^{n_I + n_A}}{n_I! \, n_A!} \int \mathbf{1}_{\mathrm{HC}}(X, \bar X) \bigl[\det(D(W) + m I)\bigr]^2 \prod_{i=1}^{n_I} (dx_i \, d\nu(\xi_i)) \prod_{j=1}^{n_A} (d\bar x_j \, d\nu(\bar\xi_j)),
$$
where $W_{ij} := w(x_i, \bar x_j; \xi_i, \bar\xi_j)$ and $\mathbf{1}_{\mathrm{HC}}(X, \bar X) = 1$ iff all $n_I + n_A$ particles have pairwise distance $d_L \ge r_0$ (including $I$–$I$, $\bar I$–$\bar I$, and $I$–$\bar I$). For $R_b \ge r_0$ and $s := R_b - r_0/2$, set
$$
\Sigma(R_b) := \frac{24 A e^{\kappa r_0}}{(\kappa r_0)^3} \bigl(2 + 2\kappa s + (\kappa s)^2\bigr) e^{-\kappa R_b}, \qquad C_1 := \Sigma(r_0), \qquad K_1 := C_1 \frac{8\pi A}{\kappa^3}.
$$
With $G := (D(W) + m I)^{-1}$, define (in the two-flavor normalization $\operatorname{Tr}(\tau^a \tau^b) = 2\delta^{ab}$ of Section 7) $\chi_{\pi, L, m}^{\mathrm{ZMZ}} := \frac{2}{V_4} \mathbb{E}[\operatorname{Tr}(G^\dagger G)]$, $\Sigma_{L,m}^{\mathrm{ZMZ}} := \frac{2}{V_4} \mathbb{E}[\operatorname{Tr} G] = m \chi_{\pi, L, m}^{\mathrm{ZMZ}}$, $\chi_{\delta, L, m}^{\mathrm{ZMZ}} := -\frac{2}{V_4} \mathbb{E}[\operatorname{Tr}(G^2)]$, and let $\mu_{L,m}^{\mathrm{ZMZ}}$ be the averaged positive spectral measure of $H(W) := -i D(W)$ per unit four-volume $V_4$ (excluding exact zero modes $\lambda = 0$). Assume $0 < z < 1/K_1$. Then, uniformly for all $L > 2 r_0$ and all $m > 0$:
1. **Bounded pion susceptibility and vanishing condensate:** $\chi_{\pi, L, m}^{\mathrm{ZMZ}} \le \frac{4 T z}{1 - z K_1}$, so $\Sigma_{L,m}^{\mathrm{ZMZ}} \le \frac{4 T z m}{1 - z K_1} \to 0$ as $m \to 0^+$ (after $L \to \infty$).
2. **Void probability:** For every measurable $B \subset \Lambda_3$, letting $N(B)$ denote the total number of particles ($I$ and $\bar I$) in $B$,
   $$
   \mathbb{P}_{L,m}(N(B) = 0) \ge \exp\!\left(-\frac{2 z (m^2 + C_1^2)}{1 - z K_1} |B|\right).
   $$
3. **Total $U(1)_A$ susceptibility lower bound (including exact zero modes):**
   $$
   \chi_{\pi, L, m}^{\mathrm{ZMZ}} - \chi_{\delta, L, m}^{\mathrm{ZMZ}} \ge 8 T z \exp\!\left(-\frac{8\pi r_0^3 z (m^2 + C_1^2)}{3(1 - z K_1)}\right) > 0.
   $$
4. **Absence of a spectral gap:** For every $\varepsilon \in \bigl(0, \frac{8}{5}\alpha_0 A e^{-\kappa r_0}\bigr)$, set $r_1^{\min} := \phi^{-1}\bigl(\frac{5\varepsilon}{8\alpha_0}\bigr)$ (which satisfies $r_1^{\min} > r_0$ and $r_1^{\min} \ge \frac{1}{\kappa + \gamma/r_0} \ln\frac{8\alpha_0 A}{5\varepsilon}$), $r_2^{\max} := \frac{1}{\kappa}\ln\frac{8A}{3\varepsilon}$,
   $$
   R_b := \max\!\left(r_2^{\max} + r_0, \; \frac{2}{\kappa} \ln\!\left(\frac{3072 A e^{\kappa r_0}}{(\kappa r_0)^3 \varepsilon} \max\!\left(1, \sqrt{\frac{2 z K_1}{1 - z K_1}}\right)\right)\right), \qquad R_{\mathrm{tot}} := r_2^{\max} + R_b.
   $$
   Then every vague limit point $\mu_0^{\mathrm{ZMZ}}$ of $\mu_{L,m}^{\mathrm{ZMZ}}$ (taking $L \to \infty$ first, then $m \to 0^+$) satisfies
   $$
   \mu_0^{\mathrm{ZMZ}}([\varepsilon/4, 3\varepsilon/4]) \ge \liminf_{m \to 0^+} \liminf_{L \to \infty} \mu_{L,m}^{\mathrm{ZMZ}}([\varepsilon/4, 3\varepsilon/4]) \ge \frac{1875\pi}{131072} \, q_0 T z^2 \varepsilon^4 \, \frac{\ln(5/3)}{\kappa + \gamma/r_0} \, (r_1^{\min})^2 \exp\!\left(-\frac{8\pi z C_1^2}{3(1 - z K_1)} R_{\mathrm{tot}}^3\right) > 0.
   $$
   In particular, $\lambda_g^{\mathrm{ZMZ}} = \inf \operatorname{supp}(\mu_0^{\mathrm{ZMZ}}) = 0$.

*Proof.* *Step 1 (Hard-core packing).* Since $L > 2 r_0$, for any hard-core set $\{y_k\} \subset \Lambda_3$ the open balls $B_L(y_k, r_0/2)$ are pairwise disjoint and each has volume $\frac{\pi}{6} r_0^3$. Thus $n_I + n_A \le N_{\max} := \lfloor 6 L^3 / (\pi r_0^3) \rfloor$, so $Z_{L,m}$ is a finite sum with $1 \le Z_{L,m} < \infty$, and $\mu_{L,m}^{\mathrm{ZMZ}}((0,\infty)) \le \frac{6T}{\pi r_0^3}$ uniformly in $L, m$. If $d_L(x, y_k) \ge R_b \ge r_0$ for all $k$, then every $y \in B_L(y_k, r_0/2)$ obeys $d_L(x, y) \ge R_b - r_0/2 = s$ and $d_L(x, y_k) \ge d_L(x, y) - r_0/2$. Identifying $\Lambda_3$ with $x + [-L/2, L/2)^3 \subset \mathbb{R}^3$ (where $d_L(x, x + \mathbf{y}) = |\mathbf{y}|$),
$$
\sum_k A e^{-\kappa d_L(x, y_k)} \le \frac{6 A e^{\kappa r_0 / 2}}{\pi r_0^3} \int_{|\mathbf{y}| \ge s} e^{-\kappa |\mathbf{y}|} \, d^3 y = \frac{24 A e^{\kappa r_0 / 2}}{(\kappa r_0)^3} e^{-\kappa s} \bigl(2 + 2\kappa s + (\kappa s)^2\bigr) = \Sigma(R_b).
$$
Since $8 e^{u/2} \ge 8(1 + u/2 + u^2/8) = 2 + 2u + u^2 + (6 + 2u) > 2 + 2u + u^2$ for all $u \ge 0$ and $s < R_b$, we also have $\Sigma(R_b) \le \frac{192 A e^{\kappa r_0}}{(\kappa r_0)^3} e^{-\kappa R_b / 2}$. Moreover, $\int_{\Lambda_3} A e^{-\kappa d_L(x, y)} \, dy \le \int_{\mathbb{R}^3} A e^{-\kappa |\mathbf{y}|} \, d^3 y = \frac{8\pi A}{\kappa^3}$.

*Step 2 (Pointwise inhomogeneous Campbell–Mecke bound).* Consider any measurable spatially varying fugacity $\tilde z : \Lambda_3 \to [0, z]$, replacing $z^{n_I + n_A}$ by $\prod_i \tilde z(x_i) \prod_j \tilde z(\bar x_j)$, with expectation $\mathbb{E}_{\tilde z}$ and partition function $Z[\tilde z] \ge 1$. For any $x \in \Lambda_3$, $\bar\xi \in \Xi$, and configuration $(X, \bar X)$, let $u(x, \bar\xi)_i := w(x_i, x; \xi_i, \bar\xi)$ and write $\mathbf{1}_{\mathrm{free}}(x) := \mathbf{1}_{\{N(B_L(x, r_0)) = 0\}}$; similarly let $v(y, \xi)_j := \overline{w(y, \bar x_j; \xi, \bar\xi_j)}$. Define
$$
\rho_A(x) := \int_\Xi \mathbb{E}_{\tilde z}\!\left[\mathbf{1}_{\mathrm{free}}(x)\bigl(1 + u(x, \bar\xi)^\dagger G_I u(x, \bar\xi)\bigr)\right] d\nu(\bar\xi), \qquad
\rho_I(y) := \int_\Xi \mathbb{E}_{\tilde z}\!\left[\mathbf{1}_{\mathrm{free}}(y)\bigl(1 + v(y, \xi)^\dagger G_A v(y, \xi)\bigr)\right] d\nu(\xi).
$$
By permutation symmetry of the $n_I$ instantons (the Campbell–Mecke identity: pulling out one term turns $\frac{n_I}{n_I!}$ into $\frac{1}{(n_I - 1)!}$) and Lemma 6.1(1), for every nonnegative measurable $f : \Lambda_3 \to [0, \infty)$,
$$
\mathbb{E}_{\tilde z}\!\left[\sum_{i=1}^{n_I} f(x_i) (G_I)_{ii}\right] = \int_{\Lambda_3} f(y) \tilde z(y) \rho_I(y) \, dy, \qquad
\mathbb{E}_{\tilde z}\!\left[\sum_{j=1}^{n_A} f(\bar x_j) (G_A)_{jj}\right] = \int_{\Lambda_3} f(x) \tilde z(x) \rho_A(x) \, dx.
$$
Because $G_I$ is positive semidefinite, $|(G_I)_{ik}| \le \sqrt{(G_I)_{ii}(G_I)_{kk}} \le \frac{1}{2}((G_I)_{ii} + (G_I)_{kk})$, so whenever $\mathbf{1}_{\mathrm{free}}(x) = 1$,
$$
u(x, \bar\xi)^\dagger G_I u(x, \bar\xi) \le \|u(x, \bar\xi)\|_1 \sum_{i=1}^{n_I} |u(x, \bar\xi)_i| (G_I)_{ii} \le C_1 \sum_{i=1}^{n_I} A e^{-\kappa d_L(x, x_i)} (G_I)_{ii}.
$$
Taking $\mathbb{E}_{\tilde z}$ and applying the Campbell–Mecke identity above (with $\tilde z(y) \le z$) gives, for every $x \in \Lambda_3$ and $\bar\xi \in \Xi$,
$$
\mathbb{E}_{\tilde z}\!\left[\mathbf{1}_{\mathrm{free}}(x) \, u(x, \bar\xi)^\dagger G_I u(x, \bar\xi)\right] \le z C_1 \int_{\Lambda_3} A e^{-\kappa d_L(x, y)} \rho_I(y) \, dy \le z K_1 \sup_{y \in \Lambda_3} \rho_I(y),
$$
and symmetrically $\mathbb{E}_{\tilde z}[\mathbf{1}_{\mathrm{free}}(y) \, v(y, \xi)^\dagger G_A v(y, \xi)] \le z K_1 \sup_{x \in \Lambda_3} \rho_A(x)$ for every $y \in \Lambda_3$ and $\xi \in \Xi$. Set $S := \max(\sup_x \rho_A(x), \sup_y \rho_I(y))$. For fixed $m > 0$, $\|G_I\|_{\mathrm{op}}, \|G_A\|_{\mathrm{op}} \le m^{-2}$ and $\|u\|_2 \le \|u\|_1 \le C_1$, so $S \le 1 + C_1^2 / m^2 < \infty$. Since $S \le 1 + z K_1 S$ and $z K_1 < 1$, we obtain $S \le (1 - z K_1)^{-1}$ (and hence also $\mathbb{E}_{\tilde z}[\mathbf{1}_{\mathrm{free}}(y) \, v(y, \xi)^\dagger G_A v(y, \xi)] \le \frac{z K_1}{1 - z K_1}$).

*Step 3 (Proof of 1, 2, and 3).* For (1), take $\tilde z \equiv z$ and $f \equiv 1$. Since $G^\dagger G = \operatorname{diag}(G_I, G_A)$, $\chi_{\pi, L, m}^{\mathrm{ZMZ}} = \frac{2T}{L^3} z \int_{\Lambda_3} (\rho_I + \rho_A) \le \frac{4 T z}{1 - z K_1}$. Also $\operatorname{Tr} G = m(\operatorname{Tr} G_I + \operatorname{Tr} G_A) = m \operatorname{Tr}(G^\dagger G)$.

For (2), set $z_t(x) := t z$ for $x \in B$ and $z_t(x) := z$ for $x \notin B$ ($t \in [0, 1]$). Then $Z(t) := Z[z_t] \ge 1$ is a polynomial in $t$ of degree at most $N_{\max}$, with $Z(0)/Z(1) = \mathbb{P}_{L,m}(N(B) = 0)$. Differentiating $t^{N(B)}$ and applying Lemma 6.1(1) (noting $(s/m)^2 = s (s/m^2) \le (m^2 + \|u\|_2^2)(1 + u^\dagger G_I u) \le (m^2 + C_1^2)(1 + u^\dagger G_I u)$) gives
$$
\frac{d}{dt} \ln Z(t) \le z (m^2 + C_1^2) \int_B \bigl(\rho_A^{(t)}(x) + \rho_I^{(t)}(x)\bigr) \, dx \le \frac{2 z (m^2 + C_1^2)}{1 - z K_1} |B|.
$$
Integrating from $t = 0$ to $t = 1$ yields (2).

For (3), since $D$ is skew-Hermitian, $G^\dagger G + G^2 = (m - D)^{-1}(m + D)^{-1} + (m + D)^{-2}$; evaluating on eigenvalues $0$ (giving $2/m^2$) and $\pm i\lambda$ (giving $\frac{4m^2}{(\lambda^2+m^2)^2}$) yields $\operatorname{Tr}(G^\dagger G + G^2) = 2 m^2 (\operatorname{Tr} G_I^2 + \operatorname{Tr} G_A^2)$. By Campbell–Mecke and the last inequality of Lemma 6.1(1),
$$
\mathbb{E}_{L,m}[m^2 \operatorname{Tr} G_A^2] \ge \mathbb{E}_{L,m}\!\left[\sum_{j=1}^{n_A} m^2 (G_A)_{jj}^2\right] = z \int_{\Lambda_3} \mathbb{P}_{L,m}(N(B_L(x, r_0)) = 0) \, dx,
$$
and identically for $G_I^2$. Since $L > 2 r_0$, $|B_L(x, r_0)| = \frac{4\pi}{3} r_0^3$. Multiplying the sum by $\frac{4T}{L^3}$ and applying (2) gives (3).

*Step 4 (Proof of 4).* Note that $\phi$ is strictly decreasing on $[r_0, \infty)$ with $\phi(r_0) = A e^{-\kappa r_0} > \frac{5\varepsilon}{8\alpha_0}$ and $\phi(r) \to 0$, so $r_1^{\min} > r_0$. Because $-\frac{d}{dr}\ln\phi(r) = \kappa + \frac{\gamma}{r} \le \kappa + \frac{\gamma}{r_0}$ for $r \ge r_0$, we have $\ln\frac{\phi(r_0)}{\phi(r_1^{\min})} \le (\kappa + \frac{\gamma}{r_0})(r_1^{\min} - r_0)$, which rearranges to $r_1^{\min} \ge \frac{\gamma + \ln(8\alpha_0 A / (5\varepsilon))}{\kappa + \gamma/r_0} \ge \frac{1}{\kappa + \gamma/r_0}\ln\frac{8\alpha_0 A}{5\varepsilon}$. For any $a_0 \in [\alpha_0, 1]$, put $r_1(a_0) := \phi^{-1}(\frac{5\varepsilon}{8 a_0})$ and $r_2(a_0) := \phi^{-1}(\frac{3\varepsilon}{8 a_0})$. Then $r_1(a_0) \ge r_1^{\min} > r_0$, $A e^{-\kappa r_2(a_0)} \ge \phi(r_2(a_0)) \ge \frac{3\varepsilon}{8}$ so $r_2(a_0) \le r_2^{\max}$, and $r_2(a_0) - r_1(a_0) \ge \frac{\ln(5/3)}{\kappa + \gamma/r_0}$. By Step 1 and the definition of $R_b$ (noting $192 \cdot 16 = 3072$),
$$
\Sigma(R_b) \le \frac{\varepsilon}{16} \min\!\left(1, \sqrt{\frac{1 - z K_1}{2 z K_1}}\right).
$$

Take $L > 2 R_{\mathrm{tot}}$ (so $r_2^{\max} < R_{\mathrm{tot}} < L/2$ and $|B_L(x, R_{\mathrm{tot}})| = \frac{4\pi}{3} R_{\mathrm{tot}}^3$). In a configuration $(X, \bar X)$, call a pair $(i, j)$ *isolated-good* if: (i) $r_0 \le d_L(x_i, \bar x_j) \le r_2^{\max}$, $|\alpha(\hat{\mathbf{r}}_{ij}, \xi_i, \bar\xi_j)| \ge \alpha_0$, and $|W_{ij}| \in [\frac{3\varepsilon}{8}, \frac{5\varepsilon}{8}]$; and (ii) no particle of $(X \setminus \{x_i\}, \bar X \setminus \{\bar x_j\})$ lies in $B_L(x_i, R_{\mathrm{tot}})$. For any isolated-good pair $(i, j)$, every other particle has distance $\ge R_{\mathrm{tot}} > R_b$ from $x_i$ and $\ge R_{\mathrm{tot}} - r_2^{\max} = R_b \ge r_2^{\max} + r_0$ from $\bar x_j$. Consequently, distinct isolated-good pairs share neither an instanton nor an anti-instanton. Writing $W_{ij} = |W_{ij}| e^{i\vartheta_{ij}}$, the unit vectors $\psi_{ij} := \frac{1}{\sqrt{2}}(e^{i\vartheta_{ij}} e_i, e_j)^T \in \mathbb{C}^{n_I} \oplus \mathbb{C}^{n_A}$ are therefore mutually orthonormal. Since $H(W) = \begin{pmatrix} 0 & W \\ W^\dagger & 0 \end{pmatrix}$, we have
$$
\|(H(W) - |W_{ij}| I)\psi_{ij}\|_2^2 = \frac{1}{2}\bigl(\|u\|_2^2 + \|v\|_2^2\bigr) \le \frac{1}{2}\bigl(\|u\|_1^2 + \|v\|_1^2\bigr) \le \Sigma(R_b)^2 \le \left(\frac{\varepsilon}{16}\right)^2,
$$
where $u, v$ are the couplings of $\bar x_j, x_i$ to the remaining particles. Because $|W_{ij}| \in [\frac{3\varepsilon}{8}, \frac{5\varepsilon}{8}]$, every $\lambda \notin [\varepsilon/4, 3\varepsilon/4]$ obeys $|\lambda - |W_{ij}|| \ge \varepsilon/8$. With $\Pi := \mathbf{1}_{[\varepsilon/4, 3\varepsilon/4]}(H(W))$, the spectral theorem gives $\langle \psi_{ij}, (I - \Pi)\psi_{ij} \rangle \le (\varepsilon/16)^2 / (\varepsilon/8)^2 = 1/4$, so $\langle \psi_{ij}, \Pi \psi_{ij} \rangle \ge 3/4$ and $\operatorname{Tr} \Pi \ge \frac{3}{4} N_{\mathrm{iso}}$, where $N_{\mathrm{iso}}$ is the number of isolated-good pairs.

Applying the two-particle Campbell–Mecke identity (pulling out one $I$ at $(x, \xi)$ and one $\bar I$ at $(\bar x, \bar\xi)$) and Lemma 6.1(2), and noting that on the event $E_x := \{N(B_L(x, R_{\mathrm{tot}})) = 0\}$ any pair satisfying (i) automatically obeys the hard-core constraint (since $r \ge r_1^{\min} > r_0$ and $R_b > r_0$), we get
$$
\mathbb{E}_{L,m}[N_{\mathrm{iso}}] \ge z^2 \int_{\Lambda_3} dx \int_{\Lambda_3} d\bar x \iint_{\Xi^2} d\nu(\xi) \, d\nu(\bar\xi) \, \mathbf{1}_{\mathrm{(i)}}(x, \bar x, \xi, \bar\xi) \, \mathbb{P}_{L,m}(E_x) \, \mathbb{E}_0\bigl[|w - \zeta|^4\bigr],
$$
where $\mathbb{E}_0 := \mathbb{E}_{L,m}[\cdot \mid E_x]$ is precisely the inhomogeneous ensemble $\mathbb{E}_{\tilde z}$ of Step 2 with $\tilde z = 0$ on $B_L(x, R_{\mathrm{tot}})$ and $\tilde z = z$ outside. Under $\mathbb{P}_0$, $\mathbf{1}_{\mathrm{free}}(x) = 1$ surely, so Step 2 gives $\mathbb{E}_0[v^\dagger G_A v] \le \frac{z K_1}{1 - z K_1}$. By Markov's inequality, $\mathbb{P}_0\bigl(v^\dagger G_A v \le \frac{2 z K_1}{1 - z K_1}\bigr) \ge \frac{1}{2}$. On that event, Lemma 6.1(2) and $\|u\|_2 \le \|u\|_1 \le \Sigma(R_b)$ give $|\zeta| \le \sqrt{\frac{2 z K_1}{1 - z K_1}} \, \Sigma(R_b) \le \frac{\varepsilon}{16}$, hence $|w - \zeta| \ge \frac{3\varepsilon}{8} - \frac{\varepsilon}{16} = \frac{5\varepsilon}{16}$. Thus $\mathbb{E}_0[|w - \zeta|^4] \ge \frac{1}{2} (\frac{5\varepsilon}{16})^4$.

Writing $\bar x = x + r \hat{\mathbf{r}}$ in spherical coordinates and integrating over $r \in [r_1(|\alpha|), r_2(|\alpha|)]$, then $(\xi, \bar\xi)$ with $|\alpha| \ge \alpha_0$, then $\hat{\mathbf{r}} \in S^2$, gives at least $4\pi q_0 (r_1^{\min})^2 \frac{\ln(5/3)}{\kappa + \gamma/r_0}$. Multiplying by $\frac{3}{4} \cdot \frac{1}{2} \cdot (\frac{5\varepsilon}{16})^4 z^2$ (using $\frac{3}{4} \cdot \frac{1}{2} \cdot (\frac{5}{16})^4 \cdot 4\pi = \frac{1875\pi}{131072}$), integrating over $x \in \Lambda_3$ (factor $L^3$), dividing by $V_4 = L^3 / T$, and applying part (2) to $B_L(x, R_{\mathrm{tot}})$ yields the lower bound with $m^2 + C_1^2$ in the exponent. Taking $\liminf_{L\to\infty}$, then $\liminf_{m\to 0^+}$ (sending $m^2 \to 0$), and applying Lemma 2.4(2) proves (4). $\square$

**Remark 6.3 (Asymptotics, isolated-pair limit, and certified benchmark).** As $\varepsilon \to 0^+$ at fixed $z \in (0, 1/K_1)$, $R_{\mathrm{tot}} = \frac{3}{\kappa}\ln(1/\varepsilon) + O(1)$, so Theorem 6.2(4) gives a quasi-polynomial tail $\exp(-O(z (\ln(1/\varepsilon))^3))$, which decays much more slowly than the heuristic Polyakov-loop-island tail $\exp(-O((T/\varepsilon)^3))$ of Remark 5.3. For a single isolated pair ($\gamma = 0$, $\alpha \equiv 1$, $\lambda = A e^{-\kappa r}$, $z \to 0$ at fixed $\lambda$), the two-body density is $\rho_{\mathrm{mol}}(\lambda) = T z^2 \cdot 4\pi r(\lambda)^2 |dr/d\lambda| \lambda^4 = \frac{4\pi T z^2}{\kappa^3} \lambda^3 \ln^2(A/\lambda)$ (integrating to $\sim \varepsilon^4 \ln^2(A/\varepsilon)$); compare the quasi-instanton analysis of [11, Eqs. (18), (20)] and [12, Eqs. (4.7), (4.10)]. Note that in part (3), the lower bound covers the *total* $\chi_\pi^{\mathrm{ZMZ}} - \chi_\delta^{\mathrm{ZMZ}}$ including the exact zero-mode contribution $\frac{4T}{m^2 L^3}\mathbb{E}[N_0]$; we do not prove here that $\mathbb{E}[N_0] / L^3 \to 0$ as $L \to \infty$ at fixed $m > 0$ (though in a dilute gas $\mathbb{E}[|n_I - n_A|] = O(L^{3/2})$ is expected). For the benchmark $T = 1$, $\kappa = \pi$, $r_0 = 1$, $A = 1$, $\gamma = 0$, $\alpha_0 = q_0 = 1$, and $z = 1/(2 K_1)$, `verify.py` certifies $C_1 = [5.8896414 \pm 2.27 \times 10^{-8}]$, $K_1 = [4.7739635 \pm 1.54 \times 10^{-8}]$, and: at $\varepsilon = 1/100$, $R_{\mathrm{tot}} = [9.8562941 \pm 1.15 \times 10^{-8}]$, $\ln(\mathrm{lb}) = [-58312.078 \pm 2.91 \times 10^{-4}]$; at $\varepsilon = 1/1000$, $R_{\mathrm{tot}} = [12.055101 \pm 9.20 \times 10^{-8}]$, $\ln(\mathrm{lb}) = [-106677.72 \pm 7.27 \times 10^{-4}]$. In addition, `verify.py` checks the two one-particle $G_A$ Campbell–Mecke identities and the bounds of (1)–(2) exhaustively in exact $\mathbb{Q}$ over all $3^4 = 81$ configurations of a discrete 4-site hard-core analogue ($P_0 = [0.98566899 \pm 4.24 \times 10^{-9}] \ge [0.39813476 \pm 4.58 \times 10^{-9}]$).

---

## 7. Conditional Ginsparg–Wilson and Continuum-Measure Consequences

Finally, we clarify the exact logical relation between a spectral gap, effective $U(1)_A$ restoration, the topological susceptibility $\chi_t$, and analyticity at zero mass, taking care with the order of limits $V \to \infty$ before $m \to 0^+$.

Let $D = D(U)$ be a $\gamma_5$-Hermitian Ginsparg–Wilson operator [38] on $\mathcal{H} = \ell^2(\Lambda; \mathbb{C}^4 \otimes \mathbb{C}^3)$ ($V_4 = a^4 N_t L^3$, $a > 0$) satisfying $\gamma_5 D + D \gamma_5 = a D \gamma_5 D$ [6, Eq. (3.1)] and $D^\dagger = \gamma_5 D \gamma_5$. For $m \in (0, 2/a)$, set $D(m) := (1 - \frac{am}{2}) D + m I$ and define the subtracted propagator
$$
G := \left(I - \frac{a}{2} D\right) D(m)^{-1} = \frac{1}{1 - am/2}\left(D(m)^{-1} - \frac{a}{2} I\right),
$$
which obeys $\gamma_5 G \gamma_5 = G^\dagger$. Let $N_\pm := \dim(\ker D \cap \ker(\gamma_5 \mp I))$, $N_0 := N_+ + N_- = \dim \ker D$, and $Q := N_+ - N_-$ (the index [5, Eqs. (10), (12)]). Let $\tilde\mu_{V,m}$ be the averaged measure on $(0, \infty)$ per unit four-volume counting each complex-conjugate eigenvalue pair $(z, \bar z)$ of $D$ ($z = \frac{1}{a}(1 - e^{-i\varphi})$, $\varphi \in (0, \pi)$) once at its stereographically projected value $\tilde\lambda := \frac{2}{a}\tan(\varphi/2) = |z| / \sqrt{1 - a^2 |z|^2 / 4}$ (so $\tilde\mu_{V,m}((0,\infty)) \le 6/a^4$), and let $n_0(V, m) := V_4^{-1} \mathbb{E}_{V,m}[N_0]$.

For $N_f = 2$ degenerate flavors $\psi = (u, d)^T$ with Pauli matrices $\tau^a$ ($\operatorname{Tr}(\tau^a \tau^b) = 2\delta^{ab}$), using the rotated field $\hat\psi := (I - \frac{a}{2} D)\psi$—whose bilinears below transform covariantly under the asymmetric lattice chiral rotation $\delta_a \psi = i\theta T_a \gamma_5 (I - a D)\psi$, $\delta_a \bar\psi = i\theta \bar\psi T_a \gamma_5$ of [10, Sec. II, Eqs. (4), (7)–(8), (16)–(17)] (at $R = 1$, since $(I - \frac{a}{2} D)\gamma_5 (I - a D) = \gamma_5 (I - \frac{a}{2} D)$; cf. [6, Eq. (4.1)] for Lüscher's original symmetric transformation of the massless action)—and Grassmann Wick contractions $\langle \hat\psi_f \bar\psi_{f'} \rangle_F = \delta_{ff'} G$ for $S^0 = \bar\psi \hat\psi$, $P^0 = \bar\psi i\gamma_5 \hat\psi$, $S^a = \bar\psi \tau^a \hat\psi$, $P^a = \bar\psi i\gamma_5 \tau^a \hat\psi$ (no sum on $a$), define the susceptibilities and topological susceptibility:
$$
\Sigma_{V,m} := \frac{2}{V_4} \mathbb{E}_{V,m}[\operatorname{Tr} G], \qquad
\chi_{\pi, V, m}^{\mathrm{GW}} := \frac{2}{V_4} \mathbb{E}_{V,m}[\operatorname{Tr}(G^\dagger G)], \qquad
\chi_{\delta, V, m}^{\mathrm{GW}} := -\frac{2}{V_4} \mathbb{E}_{V,m}[\operatorname{Tr}(G^2)],
$$
$$
\chi_{\eta, V, m}^{\mathrm{GW}} := \frac{2}{V_4} \mathbb{E}_{V,m}[\operatorname{Tr}(G^\dagger G)] - \frac{4}{V_4} \operatorname{Var}_{V,m}(\operatorname{Tr}(\gamma_5 G)), \qquad
\chi_{t, V, m} := \frac{1}{V_4} \operatorname{Var}_{V,m}(Q)
$$
(so $\chi_{t, V, m} = V_4^{-1} \mathbb{E}_{V,m}[Q^2]$ whenever $\mathbb{E}_{V,m}[Q] = 0$, e.g., by parity invariance). Write $\bar n_0(m) := \limsup_{V\to\infty} n_0(V, m)$, $\bar w_m(\Lambda) := \limsup_{V\to\infty} \tilde\mu_{V,m}((0, \Lambda))$, and $\bar\chi_\pi(m) := \limsup_{V\to\infty} \chi_{\pi, V, m}^{\mathrm{GW}}$ (note that using $\bar w_m$ avoids losing eigenvalues that shrink toward $0$ as $V \to \infty$; if $\tilde\mu_{V,m} \to \tilde\mu_m$ weakly on $[0, \infty)$ with $\tilde\mu_m(\{0, \Lambda\}) = 0$, then $\bar w_m(\Lambda) = \tilde\mu_m((0, \Lambda))$).

### Theorem 7.1 (Ginsparg–Wilson gap consequences, shrinking-gap exclusion, and counterexamples)

For every finite lattice $\Lambda$ and $m \in (0, 2/a)$, we have $Q = -\frac{a}{2}\operatorname{Tr}(\gamma_5 D) = m \operatorname{Tr}(\gamma_5 G)$, $\Sigma_{V,m} = m \chi_{\pi, V, m}^{\mathrm{GW}}$, $\chi_{\pi, V, m}^{\mathrm{GW}} - \chi_{\eta, V, m}^{\mathrm{GW}} = \frac{4}{m^2} \chi_{t, V, m}$,
$$
\chi_{\pi, V, m}^{\mathrm{GW}} = \frac{2 n_0(V, m)}{m^2} + 4 \int_{(0,\infty)} \frac{d\tilde\mu_{V,m}(\tilde\lambda)}{\tilde\lambda^2 + m^2}, \qquad
\chi_{\pi, V, m}^{\mathrm{GW}} - \chi_{\delta, V, m}^{\mathrm{GW}} = \frac{4 n_0(V, m)}{m^2} + 8 m^2 \int_{(0,\infty)} \frac{d\tilde\mu_{V,m}(\tilde\lambda)}{(\tilde\lambda^2 + m^2)^2},
$$
and, for every integer $k \ge 1$, the $2k$-point single-trace $U(1)_A$ difference $T_{2k}(U) := (-1)^k \operatorname{Tr}\bigl((i\gamma_5 G)^{2k} - G^{2k}\bigr) = \operatorname{Tr}\bigl((G^\dagger G)^k - (-G^2)^k\bigr)$ satisfies
$$
0 \le T_{2k}(U) = \frac{1 - (-1)^k}{m^{2k}} N_0 + \sum_{\text{pairs } j} \frac{4 \sin^2(k \vartheta_j)}{(\tilde\lambda_j^2 + m^2)^k} \le \frac{1 - (-1)^k}{m^{2k}} N_0 + \sum_{\text{pairs } j} \frac{4 k^2 m^2}{(\tilde\lambda_j^2 + m^2)^{k+1}},
$$
where $\vartheta_j \in (0, \pi/2)$ obeys $\sin\vartheta_j = m / \sqrt{\tilde\lambda_j^2 + m^2}$ and $\cos\vartheta_j = \tilde\lambda_j / \sqrt{\tilde\lambda_j^2 + m^2}$. Consequently:

**(a) Conditional restoration from a gap or $o(m^2)$ sub-gap weight.** For any $\lambda_g > 0$,
$$
0 \le \limsup_{V\to\infty} \bigl(\chi_{\pi, V, m}^{\mathrm{GW}} - \chi_{\delta, V, m}^{\mathrm{GW}}\bigr) \le \frac{4 \bar n_0(m)}{m^2} + \frac{8 \bar w_m(\lambda_g)}{m^2} + \min\!\left(\frac{48 m^2}{a^4 \lambda_g^4}, \, \frac{2 m^2}{\lambda_g^2 + m^2} \bar\chi_\pi(m)\right),
$$
and for every $k \ge 1$, $\limsup_{V\to\infty} V_4^{-1} \mathbb{E}_{V,m}[T_{2k}] \le \frac{1 - (-1)^k}{m^{2k}} \bar n_0(m) + \frac{4 \bar w_m(\lambda_g)}{m^{2k}} + \frac{24 k^2 m^2}{a^4 \lambda_g^{2k+2}}$. Thus, if $\bar w_m(\lambda_g) = o(m^2)$ and $\bar n_0(m) = o(m^2)$ as $m \to 0^+$, then $\limsup_{V\to\infty} (\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}}) \to 0$; if in addition $\limsup_{V\to\infty} |\chi_{\delta, V, m}^{\mathrm{GW}} - \chi_{\eta, V, m}^{\mathrm{GW}}| \to 0$ (an $SU(2)_L \times SU(2)_R$ restoration condition), then $\limsup_{V\to\infty} \chi_{t, V, m} = o(m^2)$. Under a uniform-in-$m$ gap $\bar w_m(\lambda_g) = 0$ with $\bar n_0(m) = 0$ (for small $m > 0$), $\limsup_{V\to\infty} (\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}}) = O(m^2)$ and $\limsup_{V\to\infty} V_4^{-1}\mathbb{E}_{V,m}[T_{2k}] = O(m^2)$ for all $k \ge 1$; if also $\limsup_{V\to\infty} |\chi_\delta^{\mathrm{GW}} - \chi_\eta^{\mathrm{GW}}| = O(m^2)$, then $\limsup_{V\to\infty} \chi_{t, V, m} = O(m^4)$.

**(b) Shrinking-gap exclusion.** Suppose $\Delta_0 := \limsup_{m\to 0^+} \limsup_{V\to\infty} (\chi_{\pi, V, m}^{\mathrm{GW}} - \chi_{\delta, V, m}^{\mathrm{GW}}) > 0$, $\bar n_0(m) = o(m^2)$, and $\limsup_{m\to 0^+} \bar\chi_\pi(m) \le C_\pi < \infty$ (necessarily $\Delta_0 \le 2 C_\pi$). Then for every $c > 0$,
$$
\limsup_{m \to 0^+} \frac{\bar w_m(c m)}{m^2} \ge \frac{\Delta_0}{8} - \frac{C_\pi}{4(c^2 + 1)}.
$$
In particular, any $m$-dependent gap $\lambda_g(m) \ge 0$ with $\bar w_m(\lambda_g(m)) = 0$ satisfies $\liminf_{m\to 0^+} \lambda_g(m) / m \le \sqrt{2 C_\pi / \Delta_0 - 1}$.

**(c) Non-equivalence with a chiral-limit gap (abstract-measure examples).**
- For $f_A > 0$ and $\lambda_g > 0$, the family $\tilde\mu_m := f_A m^2 \delta_{m^2} + \delta_{\lambda_g}$ (with $n_0 = 0$) converges vaguely on $(0,\infty)$ (and weakly on $[0,\infty)$) to $\tilde\mu_0 = \delta_{\lambda_g}$ (strictly positive chiral-limit gap $\lambda_g > 0$), yet $4 \int (\tilde\lambda^2 + m^2)^{-1} d\tilde\mu_m \to 4 f_A + 4/\lambda_g^2 < \infty$ (so $\Sigma_m = O(m) \to 0$) and $8 m^2 \int (\tilde\lambda^2 + m^2)^{-2} d\tilde\mu_m \to 8 f_A > 0$. Thus $\lambda_g(T) > 0$ for $\tilde\mu_0$ alone does not force $\chi_\pi - \chi_\delta \to 0$.
- Conversely, $d\tilde\mu_m(\tilde\lambda) := e^{-1/\tilde\lambda^3} \mathbf{1}_{(0,1)}(\tilde\lambda) \, d\tilde\lambda$ (with $n_0 = 0$) has $\lambda_g = 0$, yet $8 m^2 \int_{(0,1)} (\tilde\lambda^2 + m^2)^{-2} d\tilde\mu_m \le 8 m^2 \int_0^1 \tilde\lambda^{-4} e^{-1/\tilde\lambda^3} d\tilde\lambda = \frac{8}{3e} m^2 \to 0$ (and its $2k$-point integral is $O(m^2)$ for every $k \ge 1$). Thus $\chi_\pi - \chi_\delta \to 0$ does not imply $\lambda_g > 0$.

*Proof.* From $\gamma_5 D + D \gamma_5 = a D \gamma_5 D$ and $D^\dagger = \gamma_5 D \gamma_5$, we have $D + D^\dagger = a D^\dagger D = a D D^\dagger$, so $D$ is normal and its eigenvalues satisfy $|az - 1| = 1$. On $\ker D$ ($z = 0$) and $\ker(D - 2/a)$ ($z = 2/a$), $\gamma_5$ commutes with $D$; let $M_\pm := \dim(\ker(D - 2/a) \cap \ker(\gamma_5 \mp I))$. Each nonreal pair $(z, \bar z)$ spans a $2$-plane $\operatorname{span}\{u, \gamma_5 u\}$ on which $\gamma_5 = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ and $D = \operatorname{diag}(z, \bar z)$, so $\operatorname{Tr}(\gamma_5) = \operatorname{Tr}(\gamma_5 D) = \operatorname{Tr}(\gamma_5 G) = 0$ on that plane. Hence $0 = \operatorname{Tr}(\gamma_5) = (N_+ - N_-) + (M_+ - M_-)$, giving $-\frac{a}{2}\operatorname{Tr}(\gamma_5 D) = -(M_+ - M_-) = N_+ - N_- = Q$. On $z = 0$, $G = m^{-1}$; on $z = 2/a$, $G = 0$; hence $m \operatorname{Tr}(\gamma_5 G) = N_+ - N_- = Q$, and $\chi_\pi^{\mathrm{GW}} - \chi_\eta^{\mathrm{GW}} = \frac{4}{V_4}\operatorname{Var}(Q/m) = \frac{4}{m^2}\chi_{t, V, m}$. On $z = \frac{1}{a}(1 - e^{-i\varphi})$, we have $1 - \frac{a}{2} z = \frac{1}{2}(1 + e^{-i\varphi}) = e^{-i\varphi/2}\cos(\varphi/2)$ and $z = \frac{2i}{a} e^{-i\varphi/2}\sin(\varphi/2)$, so $z / (1 - \frac{a}{2}z) = i \tilde\lambda$ and $G$ has eigenvalue $(m + i\tilde\lambda)^{-1}$ (and $(m - i\tilde\lambda)^{-1}$ on $\bar z$). Summing over zero modes and pairs gives $\operatorname{Tr} G = m \operatorname{Tr}(G^\dagger G)$, the formula for $\chi_\pi^{\mathrm{GW}}$, and (using $(m+i\tilde\lambda)^{-2} + (m-i\tilde\lambda)^{-2} + 2(\tilde\lambda^2+m^2)^{-1} = 4m^2(\tilde\lambda^2+m^2)^{-2}$) the formula for $\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}}$.

For $T_{2k}$, note $(i\gamma_5 G)^2 = -\gamma_5 G \gamma_5 G = -G^\dagger G$, so $(-1)^k (i\gamma_5 G)^{2k} = (G^\dagger G)^k$. On a zero mode, $m^{-2k} - (-m^{-2})^k = (1 - (-1)^k) m^{-2k} \ge 0$; on a doubler mode, $0$. On a pair, write $r_j := \sqrt{\tilde\lambda_j^2 + m^2}$, so $m \pm i\tilde\lambda_j = r_j (\sin\vartheta_j \pm i\cos\vartheta_j) = \pm i r_j e^{\mp i\vartheta_j}$, hence $-(m \pm i\tilde\lambda_j)^{-2} = r_j^{-2} e^{\pm 2i\vartheta_j}$. Thus
$$
2 r_j^{-2k} - r_j^{-2k}\bigl(e^{2ik\vartheta_j} + e^{-2ik\vartheta_j}\bigr) = 2 r_j^{-2k}(1 - \cos(2k\vartheta_j)) = \frac{4 \sin^2(k\vartheta_j)}{(\tilde\lambda_j^2 + m^2)^k} \ge 0.
$$
By induction, $|\sin(k\vartheta)| \le k |\sin\vartheta|$ for all $k \ge 1$ ($|\sin((k+1)\vartheta)| \le |\sin(k\vartheta)||\cos\vartheta| + |\cos(k\vartheta)||\sin\vartheta| \le (k+1)|\sin\vartheta|$), giving $\sin^2(k\vartheta_j) \le k^2 m^2 / (\tilde\lambda_j^2 + m^2)$.

For (a), split the integral at $\lambda_g$: on $(0, \lambda_g)$, $8 m^2 (\tilde\lambda^2 + m^2)^{-2} \le 8/m^2$; on $[\lambda_g, \infty)$, $8 m^2 (\tilde\lambda^2 + m^2)^{-2}$ is at most both $8 m^2 / \lambda_g^4$ (times $\tilde\mu_{V,m}((0,\infty)) \le 6/a^4$ gives $48 m^2 / (a^4 \lambda_g^4)$) and $\frac{2 m^2}{\lambda_g^2 + m^2} \cdot \frac{4}{\tilde\lambda^2 + m^2}$ (giving $\frac{2 m^2}{\lambda_g^2 + m^2} \chi_{\pi, V, m}^{\mathrm{GW}}$). Taking $\limsup_{V\to\infty}$ yields the first bound; the same split on $T_{2k}$ (using $4\sin^2(k\vartheta_j)/(\tilde\lambda_j^2+m^2)^k \le 4/m^{2k}$ on $(0, \lambda_g)$ and $4 k^2 m^2 / \lambda_g^{2k+2}$ on $[\lambda_g, \infty)$) yields the second. The $\chi_t$ bounds follow from $0 \le \chi_{t, V, m} = \frac{m^2}{4}\bigl((\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}}) + (\chi_\delta^{\mathrm{GW}} - \chi_\eta^{\mathrm{GW}})\bigr)$.

For (b), note $\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}} \le 2\chi_\pi^{\mathrm{GW}}$ (since $m^2/(\tilde\lambda^2+m^2) \le 1$), so $\Delta_0 \le 2 C_\pi$. Setting $\lambda_g = c m$ in (a) gives $\limsup_{V\to\infty}(\chi_\pi^{\mathrm{GW}} - \chi_\delta^{\mathrm{GW}}) \le \frac{4\bar n_0(m)}{m^2} + \frac{8\bar w_m(cm)}{m^2} + \frac{2}{c^2 + 1}\bar\chi_\pi(m)$. Taking $\limsup_{m\to 0^+}$ and rearranging yields $\limsup_{m\to 0^+} m^{-2} \bar w_m(cm) \ge \frac{\Delta_0}{8} - \frac{C_\pi}{4(c^2 + 1)}$. If $\liminf_{m\to 0^+} \lambda_g(m)/m > \sqrt{2 C_\pi / \Delta_0 - 1}$, pick $c$ strictly between them; then $\lambda_g(m) \ge c m$ and hence $\bar w_m(cm) = 0$ for all sufficiently small $m$, contradicting $\frac{\Delta_0}{8} - \frac{C_\pi}{4(c^2+1)} > 0$.

For (c), for $\tilde\mu_m = f_A m^2 \delta_{m^2} + \delta_{\lambda_g}$, we have $\frac{f_A m^2}{m^4 + m^2} = \frac{f_A}{1 + m^2} \to f_A$ and $\frac{m^2 \cdot f_A m^2}{(m^4 + m^2)^2} = \frac{f_A}{(1 + m^2)^2} \to f_A$, while $f_A m^2 \to 0$ gives weak convergence to $\delta_{\lambda_g}$. For $e^{-1/\tilde\lambda^3} \mathbf{1}_{(0,1)}$, substituting $u = \tilde\lambda^{-3}$ gives $\int_0^1 \tilde\lambda^{-4} e^{-1/\tilde\lambda^3} d\tilde\lambda = \frac{1}{3} \int_1^\infty e^{-u} du = \frac{1}{3e}$, and similarly $\int_0^1 \tilde\lambda^{-2k-2} e^{-1/\tilde\lambda^3} d\tilde\lambda < \infty$ for all $k \ge 1$. $\square$

### Proposition 7.2 (Subtracted Stieltjes analyticity and smoothness criterion)

Let $\mu_0$ be a positive Borel measure on $(0, \infty)$ satisfying $\int_{(0,\infty)} (\lambda^2 + 1)^{-3} \, d\mu_0(\lambda) < \infty$ (accommodating 4D Weyl-law growth $\rho(\lambda) \sim c \lambda^3$). Define, for $z \in (0, \infty)$,
$$
g_3(z) := \int_{(0,\infty)} \frac{d\mu_0(\lambda)}{(\lambda^2 + z)^3}.
$$
1. For any $\lambda_g > 0$, $g_3$ extends to a holomorphic function on the disk $\{z \in \mathbb{C} : |z| < \lambda_g^2\}$ if and only if $\mu_0((0, \lambda_g)) = 0$.
2. $g_3$ extends to a function in $C^\infty([0, \infty))$ if and only if $\int_{(0,1)} \lambda^{-2n} \, d\mu_0(\lambda) < \infty$ for every integer $n \ge 1$.

*Proof.* For $z \ge z_0 > 0$ and $\lambda > 0$, $\lambda^2 + z \ge \min(1, z_0)(\lambda^2 + 1)$, so dominated convergence allows differentiating under the integral sign for all $n \ge 0$ and $z > 0$:
$$
(-1)^n g_3^{(n)}(z) = \frac{(n+2)!}{2} \int_{(0,\infty)} \frac{d\mu_0(\lambda)}{(\lambda^2 + z)^{n+3}}.
$$

(1) If $\mu_0((0, \lambda_g)) = 0$, then for any $0 < r < \lambda_g^2$, $|z| \le r$, and $\lambda \ge \lambda_g$, we have $|\lambda^2 + z| \ge \lambda^2 - r \ge (1 - r/\lambda_g^2)\lambda^2 \ge (1 - r/\lambda_g^2) \frac{\lambda_g^2}{\lambda_g^2 + 1}(\lambda^2 + 1)$. Hence the integral converges uniformly on compact subsets of $\{|z| < \lambda_g^2\}$ and defines a holomorphic extension by Morera's and Fubini's theorems. Conversely, suppose $g_3$ extends holomorphically to $\{|z| < \lambda_g^2\}$. As $z \downarrow 0$, $(\lambda^2 + z)^{-n-3} \uparrow \lambda^{-2n-6}$ monotonically for every $\lambda > 0$, so the monotone convergence theorem gives
$$
\frac{(n+1)(n+2)}{2} \int_{(0,\infty)} \lambda^{-2n-6} \, d\mu_0(\lambda) = \frac{(-1)^n g_3^{(n)}(0)}{n!} < \infty \qquad (n \ge 0).
$$
For any $0 < r < \lambda_g$, choose $r' \in (r, \lambda_g)$ and let $M_{r'} := \max_{|z| = (r')^2} |g_3(z)|$. By Cauchy's estimate and $\frac{(n+1)(n+2)}{2} \ge 1$,
$$
r^{-2n-6} \mu_0((0, r]) \le \frac{|g_3^{(n)}(0)|}{n!} \le M_{r'} (r')^{-2n} \implies \mu_0((0, r]) \le M_{r'} r^6 \left(\frac{r}{r'}\right)^{2n} \xrightarrow{n \to \infty} 0.
$$
Writing $(0, \lambda_g) = \bigcup_{k=1}^\infty (0, \lambda_g(1 - \frac{1}{k+1})]$ gives $\mu_0((0, \lambda_g)) = 0$.

(2) If $g_3$ extends to $C^\infty([0, \infty))$, the same monotone convergence argument gives $\int_{(0,1)} \lambda^{-2n-6} \, d\mu_0 < \infty$ for all $n \ge 0$, hence $\int_{(0,1)} \lambda^{-2k} \, d\mu_0 \le \int_{(0,1)} \lambda^{-2k-6} \, d\mu_0 < \infty$ for all $k \ge 1$. Conversely, if $\int_{(0,1)} \lambda^{-2k} \, d\mu_0 < \infty$ for all $k \ge 1$, then for all $z \ge 0$ and $n \ge 0$, $(\lambda^2 + z)^{-n-3} \le \lambda^{-2n-6} \mathbf{1}_{(0,1)}(\lambda) + 8(\lambda^2 + 1)^{-3} \mathbf{1}_{[1,\infty)}(\lambda) \in L^1(\mu_0)$ (since $\lambda^2 \ge \frac{1}{2}(\lambda^2 + 1)$ for $\lambda \ge 1$). By dominated convergence, each $g_3^{(n)}(z)$ has a finite limit as $z \downarrow 0$, so by the fundamental theorem of calculus $g_3$ extends to $C^\infty([0, \infty))$. $\square$

### Corollary 7.3 (Non-analyticity of the valence condensate at zero mass)

Let $\mu_0$ be any vague limit point from Theorem 3.1, Theorem 3.4(a) (with $\alpha = 1$), Theorem 3.4(b), or Theorem 6.2 (and likewise from Theorem 4.3(a) whenever (H1) holds and (H2) holds for arbitrarily small $\lambda_2 > 0$). Then $\mu_0((0,\infty)) < \infty$, $g_3(z)$ does not extend holomorphically to any neighborhood of $z = 0$, and the odd valence-condensate Stieltjes transform (cf. Cohen [24, Sec. II, Eq. (12)])
$$
f(m_v) := 2 m_v \int_{(0,\infty)} \frac{d\mu_0(\lambda)}{\lambda^2 + m_v^2}, \qquad m_v \in \mathbb{R} \setminus \{0\},
$$
does not extend to a real-analytic function on $(-\delta, \delta)$ for any $\delta > 0$.

*Proof.* By weak-$^*$ lower semicontinuity of total mass, $\mu_0((0,\infty)) < \infty$, so $\int_{(0,\infty)} (\lambda^2 + 1)^{-3} d\mu_0 < \infty$. Since $\mu_0((0, \lambda_g)) > 0$ for every $\lambda_g > 0$, Proposition 7.2(1) precludes holomorphic extension of $g_3$ to any disk around $0$. If $f$ extended to a real-analytic function on $(-\delta, \delta)$, then for some $\delta_0 \in (0, \delta]$, $f(m_v) = \sum_{k=0}^\infty c_k m_v^k$ on $(-\delta_0, \delta_0)$. Because $f(-m_v) = -f(m_v)$ on $\mathbb{R} \setminus \{0\}$, all even coefficients vanish, so $g_1(z) := \int_{(0,\infty)} (\lambda^2 + z)^{-1} d\mu_0(\lambda)$ agrees on $(0, \delta_0^2)$ with the convergent power series $\frac{1}{2} \sum_{j=0}^\infty c_{2j+1} z^j$ on $\{|z| < \delta_0^2\}$. Differentiating twice gives $g_3(z) = \frac{1}{2} g_1''(z)$, which would extend holomorphically to $\{|z| < \delta_0^2\}$, a contradiction. $\square$

---

## 8. Computational Verification, Open Gaps, and References

### 8.1. Summary of exact and certified verification (`verify.py`)

The standalone offline script `verify.py` uses only the Python standard library (`fractions`, `itertools`, `sys`), SymPy (exact symbolic algebra over $\mathbb{Q}$ and $\mathbb{Q}(i)$), and `python-flint` (`arb`, `acb`, `acb_mat`, `fmpq` at `flint.ctx.prec = 256`), with zero floating-point literals, zero `float()` calls, and zero `assert` statements (all checks go through a strict `require()` raising `RuntimeError`). Its captured output is in `check_output.txt`. It verifies:
- **Section 2:** unitarity and $\det = 1$ of $S, V$; $\|V - I_3\|_F^2 = 4(1 - \cos\alpha_1 \cos\theta_1)$; trigonometric degree $\le 1$ of all $18$ entries of $(U, \overline{U})$ in each of the $8$ angles; exact symbolic $3 \times 3$ and $5 \times 5$ Maurer–Cartan Jacobian and Haar integral $2\pi^5$; $\operatorname{Re}\operatorname{Tr} U \ge -3/2$; $(17/18)^3 = 4913/5832 > 4/5$; $\kappa_1$ and $c_{SU(3)}$ inequalities; and adversarial 1D Remez–Lagrange tests.
- **Section 3:** 1D sine-envelope norms ($R = 2, \dots, 12$); plaquette ($6$) and $1 \times 2$ rectangle ($\le 18$) link incidences; exact 4D $SU(3)$ staggered $\det(D_{\mathrm{st}} + m) > 0$, reality, and a 17-point DFT consistency check in `acb` that modes $k = \pm 7, \pm 8$ vanish on $N_t = L = 2$ (dimension $48$, $m = 1/10$ and $m = 10^{-20}$; not alias-free on its own, as the single-link degree $\le 6$ bound is proved analytically in Theorem 3.1); exact 4D $SU(3)$ staggered quasimode residual on $N_t = 2, 4$, $L = 4$, $R = 3$; Clifford algebra and $H_W(p), H_M(p)$ spectra; $s_3(2) = 14/13$, $\mu_{\mathrm{res}}(2, 12)$ and $\mu_{\mathrm{res}}(2, 16)$; $s_{L_s}'$, $s_{L_s}(1/x) = s_{L_s}(x)$, the $u$-identity, $Q_{L_s}$ factorization, and rational-grid checks of $|s_{L_s}'(x)| \le 2/x$, $|s_{L_s}(x) - s_{L_s}(\pm h_0)| \le (4/h_0)|x \mp h_0|$, and $|\operatorname{sgn}(x) \mp 1| \le (2/h_0)|x \mp h_0|$ for $L_s \in \{2, 4, 6, 8, 12, 16\}$; exact 5D block-cyclic determinant over $\mathbb{Q}(i)$ for $L_s = 2, 4, 6$ (including $-1 \in \sigma(H)$); and the Theorem 3.1 and 3.4(a) benchmarks.
- **Section 4:** exact noncommutative expansion of $D_W^\dagger D_W$ giving $1 - 30\epsilon$; all numerical inequalities of Lemmas 4.1–4.2 and Theorem 4.3; $K_{\mathrm{ov}} = N_t(4R-1)^2(16R-7)$; the Ginsparg–Wilson resolvent identity; and the Theorem 4.3(b) $\beta_g = 10^{30}$ benchmark (scanning all admissible powers $10^5, \dots, 10^{30}$).
- **Section 5:** 3D Dirichlet ground-state norm and gradient; harmonic capacity and mollified constant $105/4$; $\operatorname{Tr}(H_c^2)$ minimum; skew-Hermiticity of $\gamma_0 \gamma_j$; $B_4$ Fourier series; Debye mass $4/3$; exact polynomial $v(y)$, factored $v'(y)$, root count on $[0, 1/4]$, symmetry $v(y) = v(1/2 - y)$, extrema $13/32$ and $1/2$, and $13\pi^6/24$.
- **Section 6:** exact 1- and 2-particle Schur-complement identities over $\mathbb{Q}(i)$ for $(n_I, n_A) \in \{(0,0), (1,0), (0,2), (2,3), (3,3)\}$; exhaustive 81-configuration discrete 4-site hard-core ensemble in $\mathbb{Q}$; packing integral, $1875/131072$, isolated-pair density $\rho_{\mathrm{mol}}$; and the Theorem 6.2 benchmarks.
- **Section 7:** exact $4 \times 4$ Ginsparg–Wilson block ($Q = +1$) identities (including the asymmetric rotation identity $(I - \frac{1}{2}D)\gamma_5(I - D) = \gamma_5(I - \frac{1}{2}D)$); $2k$-point single-trace identity for $k = 1, \dots, 5$; both Theorem 7.1(c) counterexamples (the limits of the first and $\int_0^1 \tilde\lambda^{-4} e^{-1/\tilde\lambda^3} d\tilde\lambda = 1/(3e)$ for the second); and $g_3^{(n)}(z)$ for $n = 0, \dots, 6$.

### 8.2. Remaining open obstacles toward PC-7880

1. **Continuum limit ($a \to 0$) uniformity:** Proving a lower bound on $\mu_0([\lambda_1, \lambda_2])$ that survives $a \to 0$ at fixed physical $T = (a N_t)^{-1}$ and $\varepsilon > 0$ (and constructing the continuum thermal QCD measure itself) requires controlling UV fluctuations inside a Polyakov-loop island or around a caloron–anticaloron pair without freezing every individual lattice link to a ball of radius $\eta$.
2. **Exact dynamical overlap at fixed $\beta_g$ and without admissibility:** Removing (H1) and (H2) in Theorem 4.3(a) (or proving (H2) at arbitrary fixed $\beta_g$ on $\mathcal{A}_{\epsilon_1}$ and extending to $L_s \to \infty$ uniformly in Theorem 3.4(a)), as well as covering stout-smeared links and $\alpha \ne 1$ Möbius DWF on $(0, \mu_{\mathrm{res}}(\alpha, L_s)/a)$.
3. **Full continuum semiclassical ZMZ:** Removing the hard-core cutoff $r_0 > 0$ and small-fugacity restriction $z < 1/K_1$ in Theorem 6.2, proving $\mathbb{E}[N_0]/L^3 \to 0$ at fixed $m > 0$ in Theorem 6.2(3), and rigorously coupling the ZMZ to bulk Dirac modes and the 4D Yang–Mills measure (including a full 4D PDE reduction for glued Harrington–Shepard pairs).
4. **Uniform-in-$m$ versus chiral-limit gap:** Even if continuum QCD satisfied $\lambda_g(T) = 0$ (or $\lambda_g(T) > 0$), Theorem 7.1(c) shows that deciding effective $U(1)_A$ restoration additionally requires controlling $\tilde\mu_m((0, c m))$ at scale $O(m^2)$ as $m \to 0^+$.

### 8.3. References

#### Part A: Directly opened primary sources (refereed journal articles)

- [1] Thomas D. Cohen, *QCD inequalities, the high temperature phase of QCD, and $U(1)_A$ symmetry* (arXiv title: *The High Temperature Phase of QCD and $U(1)_A$ Symmetry*), Phys. Rev. D **54**, R1867–R1870 (1996), https://doi.org/10.1103/PhysRevD.54.R1867, https://arxiv.org/abs/hep-ph/9601216v2.
- [2] Su H. Lee and T. Hatsuda, *$U_A(1)$ symmetry restoration in QCD with $N_f$ flavors*, Phys. Rev. D **54**, R1871–R1873 (1996), https://doi.org/10.1103/PhysRevD.54.R1871, https://arxiv.org/abs/hep-ph/9601373v1.
- [3] T. Schäfer and E. V. Shuryak, *Instantons in QCD*, Rev. Mod. Phys. **70**, 323–425 (1998) (INSPIRE lists 323–426), https://doi.org/10.1103/RevModPhys.70.323, https://arxiv.org/abs/hep-ph/9610451v3.
- [4] Herbert Neuberger, *Exactly massless quarks on the lattice*, Phys. Lett. B **417**, 141–144 (1998), https://doi.org/10.1016/S0370-2693(97)01368-3, https://arxiv.org/abs/hep-lat/9707022v3.
- [5] Peter Hasenfratz, Victor Laliena, and Ferenc Niedermayer, *The index theorem in QCD with a finite cut-off*, Phys. Lett. B **427**, 125–131 (1998), https://doi.org/10.1016/S0370-2693(98)00315-3, https://arxiv.org/abs/hep-lat/9801021v2.
- [6] Martin Lüscher, *Exact chiral symmetry on the lattice and the Ginsparg-Wilson relation*, Phys. Lett. B **428**, 342–345 (1998), https://doi.org/10.1016/S0370-2693(98)00423-7, https://arxiv.org/abs/hep-lat/9802011v1.
- [7] Pilar Hernández, Karl Jansen, and Martin Lüscher, *Locality properties of Neuberger's lattice Dirac operator*, Nucl. Phys. B **552**, 363–378 (1999), https://doi.org/10.1016/S0550-3213(99)00213-8, https://arxiv.org/abs/hep-lat/9808010v2.
- [8] Falk Bruckmann, Tamás G. Kovács, and Sebastian Schierenberg, *Anderson localization through Polyakov loops: Lattice evidence and random matrix model*, Phys. Rev. D **84**, 034505 (2011), https://doi.org/10.1103/PhysRevD.84.034505, https://arxiv.org/abs/1105.5336v3.
- [9] Richard C. Brower, Harmut Neff, and Kostas Orginos, *The Möbius domain wall fermion algorithm*, Comput. Phys. Commun. **220**, 1–19 (2017), https://doi.org/10.1016/j.cpc.2017.01.024, https://arxiv.org/abs/1206.5214v2.
- [10] Sinya Aoki, Hidenori Fukaya, and Yusuke Taniguchi, *Chiral symmetry restoration, the eigenvalue density of the Dirac operator, and the axial $U(1)$ anomaly at finite temperature*, Phys. Rev. D **86**, 114512 (2012), https://doi.org/10.1103/PhysRevD.86.114512, https://arxiv.org/abs/1209.2061v3.
- [11] Takuya Kanazawa and Naoki Yamamoto, *Quasi-instantons in QCD with chiral symmetry restoration*, Phys. Rev. D **91**, 105015 (2015), https://doi.org/10.1103/PhysRevD.91.105015, https://arxiv.org/abs/1410.3614v2.
- [12] Takuya Kanazawa and Naoki Yamamoto, *$U(1)$ axial symmetry and Dirac spectra in QCD at high temperature*, J. High Energy Phys. **01** (2016) 141, https://doi.org/10.1007/JHEP01(2016)141, https://arxiv.org/abs/1508.02416v2.
- [13] Matteo Giordano, Tamás G. Kovács, and Ferenc Pittler, *An Anderson-like model of the QCD chiral transition*, J. High Energy Phys. **06** (2016) 007, https://doi.org/10.1007/JHEP06(2016)007, https://arxiv.org/abs/1603.09548v2.
- [14] Vicente Azcoiti, *Topology in the $SU(N_f)$ chiral symmetry restored phase of unquenched QCD and axion cosmology*, Phys. Rev. D **94**, 094505 (2016), https://doi.org/10.1103/PhysRevD.94.094505, https://arxiv.org/abs/1609.01230v3.
- [15] A. Tomiya, G. Cossu, S. Aoki, H. Fukaya, S. Hashimoto, T. Kaneko, and J. Noaki (JLQCD Collaboration), *Evidence of effective axial $U(1)$ symmetry restoration at high temperature QCD*, Phys. Rev. D **96**, 034509 (2017), https://doi.org/10.1103/PhysRevD.96.034509, https://arxiv.org/abs/1612.01908v3.
- [16] Matteo Giordano and Tamás G. Kovács, *Localization of Dirac Fermions in Finite-Temperature Gauge Theory*, Universe **7**, 194 (2021), https://doi.org/10.3390/universe7060194, https://arxiv.org/abs/2104.14388v2.
- [17] L. Ya. Glozman, *Chiral spin symmetry and hot/dense QCD*, Prog. Part. Nucl. Phys. **131**, 104049 (2023), https://doi.org/10.1016/j.ppnp.2023.104049, https://arxiv.org/abs/2209.10235v2.
- [18] Vicente Azcoiti, *Spectral density of the Dirac-Ginsparg-Wilson operator, chiral $U(1)_A$ anomaly, and analyticity in the high temperature phase of QCD*, Phys. Rev. D **107**, 114516 (2023), https://doi.org/10.1103/PhysRevD.107.114516, https://arxiv.org/abs/2304.14725v2.
- [19] Tamás G. Kovács, *Fate of Chiral Symmetries in the Quark-Gluon Plasma from an Instanton-Based Random Matrix Model of QCD*, Phys. Rev. Lett. **132**, 131902 (2024), https://doi.org/10.1103/PhysRevLett.132.131902, https://arxiv.org/abs/2311.04208v2.
- [20] Matteo Giordano, *Constraints on the Dirac spectrum from chiral symmetry restoration*, Phys. Rev. D **110**, L091504 (2024), https://doi.org/10.1103/PhysRevD.110.L091504, https://arxiv.org/abs/2404.03546v2.
- [21] Matteo Giordano, *Comment on "Chiral symmetry restoration, the eigenvalue density of the Dirac operator, and the axial $U(1)$ anomaly at finite temperature"*, Phys. Rev. D **114**, 018501 (2026), https://doi.org/10.1103/xs2n-c7t9, https://arxiv.org/abs/2510.24403v3.
- [22] Ravi Shanker, Harshit Pandey, and Sayantan Sharma, *Imprints of $U_A(1)$ chiral anomaly and disorder in the Dirac eigenspectrum of QCD at finite temperature*, Phys. Rev. D **114**, 014519 (2026), https://doi.org/10.1103/571b-lm3m, https://arxiv.org/abs/2602.24227v3.
- [23] Sinya Aoki and Hidenori Fukaya, *Reply to "Comment on 'Chiral symmetry restoration, the eigenvalue density of the Dirac operator, and the axial $U(1)$ anomaly at finite temperature'"*, Phys. Rev. D **114**, 018502 (2026), https://doi.org/10.1103/dk71-9mzv, https://arxiv.org/abs/2606.10462v1.

#### Part B: Directly opened conference proceedings and unrefereed preprints (never used as proof premises)

- [24] Thomas D. Cohen, *The Spectral Density of the Dirac Operator above $T_c$ Rep*, APCTP Workshop on Astro-Hadron Physics proceedings, pp. 100–114 (1998), https://arxiv.org/abs/nucl-th/9801061v1 (conference proceedings; no DOI).
- [25] Tamas G. Kovacs, *Gapless Dirac Spectrum at High Temperature*, PoS(LATTICE 2008) 198 (2008; Crossref issued 2009), https://doi.org/10.22323/1.066.0198, https://arxiv.org/abs/0810.4763v1 (conference proceedings).
- [26] Matteo Giordano, *Dirac spectrum in the chirally symmetric phase of a gauge theory. I* (2025), https://arxiv.org/abs/2510.24381v1 (unrefereed preprint).
- [27] Matteo Giordano, *Dirac spectrum in the chirally symmetric phase of a gauge theory. II* (2025), https://arxiv.org/abs/2510.24392v1 (unrefereed preprint).
- [28] Ryan Bignell, Gert Aarts, Chris Allton, Benjamin Jäger, Seyong Kim, Jon-Ivar Skullerud, and Antonio Smecca, *$U(1)_A$ symmetry restoration at finite temperature with mesonic correlators*, PoS(LATTICE2025) 106 (2026), https://doi.org/10.22323/1.518.0106, https://arxiv.org/abs/2601.21178v1 (conference proceedings, unrefereed).
- [29] Gert Aarts, Chris Allton, Ryan Bignell, Benjamin Jäger, Seyong Kim, Jon-Ivar Skullerud, and Antonio Smecca, *On the effective restoration of $U(1)_A$ symmetry at finite temperature* (2026), https://arxiv.org/abs/2604.11916v1 (unrefereed preprint).
- [30] Heng-Tong Ding, *Axial $U(1)$ Symmetry Breaking in Hot QCD: From Topology to the Chiral Phase Transition* (2026), https://arxiv.org/abs/2609.21907v1 (unrefereed preprint).
- [31] Heng-Tong Ding, Jin-Biao Gu, José Javier Hernández Hernández, Sheng-Tai Li, and Jia Ni, *Chiral Response of QCD Topology across the Thermal Crossover* (2026), https://arxiv.org/abs/2611.09150v1 (unrefereed preprint).

#### Part C: Bibliography-cited classics and Publisher's Note (full text not opened; metadata verified via Crossref, and also INSPIRE-HEP for [36, 37, 40]; attribution only, never used as unproved premises)

- [32] John Kogut and Leonard Susskind, *Hamiltonian formulation of Wilson's lattice gauge theories*, Phys. Rev. D **11**, 395–408 (1975), https://doi.org/10.1103/PhysRevD.11.395.
- [33] Barry J. Harrington and Harvey K. Shepard, *Periodic Euclidean solutions and the finite-temperature Yang-Mills gas*, Phys. Rev. D **17**, 2122–2125 (1978), https://doi.org/10.1103/PhysRevD.17.2122.
- [34] T. Banks and A. Casher, *Chiral symmetry breaking in confining theories*, Nucl. Phys. B **169**, 103–125 (1980), https://doi.org/10.1016/0550-3213(80)90255-2.
- [35] David J. Gross, Robert D. Pisarski, and Laurence G. Yaffe, *QCD and instantons at finite temperature*, Rev. Mod. Phys. **53**, 43–80 (1981), https://doi.org/10.1103/RevModPhys.53.43.
- [36] Nathan Weiss, *Effective potential for the order parameter of gauge theories at finite temperature*, Phys. Rev. D **24**, 475–480 (1981), https://doi.org/10.1103/PhysRevD.24.475.
- [37] Nathan Weiss, *Wilson line in finite-temperature gauge theories*, Phys. Rev. D **25**, 2667–2672 (1982), https://doi.org/10.1103/PhysRevD.25.2667.
- [38] Paul H. Ginsparg and Kenneth G. Wilson, *A remnant of chiral symmetry on the lattice*, Phys. Rev. D **25**, 2649–2657 (1982), https://doi.org/10.1103/PhysRevD.25.2649.
- [39] Cumrun Vafa and Edward Witten, *Eigenvalue inequalities for fermions in gauge theories*, Commun. Math. Phys. **95**, 257–276 (1984), https://doi.org/10.1007/BF01212397.
- [40] A. Tomiya, G. Cossu, S. Aoki, H. Fukaya, S. Hashimoto, T. Kaneko, and J. Noaki, *Publisher's Note: Evidence of effective axial $U(1)$ symmetry restoration at high temperature QCD [Phys. Rev. D 96, 034509 (2017)]*, Phys. Rev. D **96**, 079902 (2017), https://doi.org/10.1103/PhysRevD.96.079902.
