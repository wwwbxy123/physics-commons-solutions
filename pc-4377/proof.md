# Large-$N$ Hadronic Dispersive Bootstrap for the QCD Stress-Energy Tensor with Glueball Mixing

## Abstract and Scope

**Claim classification: partial result.** We formulate a self-contained large-$N$ dispersive bootstrap for confining four-dimensional $SU(N)$ QCD with a fixed number $N_f$ of massless fundamental Dirac quark flavors (focusing on the standard chiral-symmetry-breaking regime $N_f \ge 2$, with explicit remarks on $N_f = 1$ and a separated comparison to the Veneziano limit $N_f/N$ fixed), using the conserved, renormalization-group-invariant total energy-momentum tensor $T_{\mu\nu}$ as the external probe, conditional on the standard physical inputs (A1)--(A4) (and (A5) for the global $\Lambda = \infty$ decomposition).

Because $T_{\mu\nu}$ contains a pure-gluon piece, glueball poles dominate $\langle T T \rangle$ at $O(N^2)$ while mesons enter at $O(N N_f)$, whereas in $\pi\pi \to \pi\pi$ scattering single-meson poles enter at $O(N^{-1})$ while glueball poles enter at $O(N^{-2})$; both sectors contribute at the same leading $O(N^0)$ order to the pion gravitational form factors (GFFs) $\langle 0 | T_{\mu\nu} | \pi^a \pi^b \rangle$. We formulate the exact spin-0 and spin-2 projections, Ward identities, contact terms, and rotated finite-$N$ linear-in-spectral-density positive-semidefinite (PSD) unitarity matrices; isolate four structural obstructions to a naive large-$N$ dispersive bootstrap (leading-order decoupling, next-to-leading-order sign-indefinite double poles and negative double-trace two-meson cuts plus the massless-pion infrared logarithm, $O(N^{-1/2})$ accidental or near-degenerate glueball--meson mixing, and the renormalization-group asymmetry of the $T = T_q(\mu) + T_g(\mu)$ split); and address them at the formulation level via a two-sector pinched-weight (double-zero) congruence framework coupled to the $2 \times 2$ $(T, \pi\pi)$, $3 \times 3$ $(T, \pi\pi, G_0 G_0)$, and $4 \times 4$ $(T, \bar{T}_q(\mu), \pi\pi, G_0 G_0)$ spectral matrices, finite-infrared-arc dispersion relations, and $\pi G_0 \to \pi G_0$ fixed-$t$ sum rules.

We specify the amplitudes, flavor channels, infrared cutoff, and ultraviolet subtractions of the dispersion system for pion GFF moments $b_{J,k}$, and under (A1)--(A5) establish the moment reachability condition $2k \ge p + q$ (including an explicit dyadic $(K+2)$-shell witness showing that the glueball contribution $b_{2,1}^{(G)}$ to the tensor radius is unbounded at infinite cutoff from $(a_{2,1}^{(0)}, g_{2,0}^{(G)})$ and even under a uniform Adler-function bound when no uniform-in-$K$ UV bound on $F_2$ is imposed, whereas the scalar contribution $b_{0,1}^{(G)}$ is bounded via $\Delta a_{0,0}^{(0)}$ and $b_{2,1}^{(G)}$ becomes bounded under finite-energy sum rules or $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$).

**Scope of the certified bounds and what remains open.** The certified quantitative bounds derived here are **separate single-sector bounds**: closed-form and exact-rational planar pion spin-2 (and joint $J = 0, 2$) bounds obtained inside the existing large-$N$ pion bootstrap framework [4, 16] (Theorem 6.3, reaching $35571/200000 = 0.177855$ at $n_{\max} = 6$), together with separate glueball-sector Cauchy--Schwarz positivity bounds (Theorem 6.1). In Corollary 6.5 they are combined solely by the triangle inequality, depend on unmeasured sector-resolved spectral moments and on assumption (A5), and **no joint meson--glueball bootstrap computation with mixing is carried out** (Theorems 4.4 and 5.1(2) give local propagator and congruence analyses rather than a coupled multi-sector optimization). Furthermore, the full-crossing STU inequalities of Theorem 6.4 ($w_{2,r}/\langle y^2\rangle \le 48581/50000 = 0.97162$ and $243/250 = 0.972$, plus $w_{4,4} \le g_{4,0}/21$) use massless ($s + t + u = 0$) gapped null constraints: for massive $G_0 G_0 \to G_0 G_0$ ($s + t + u = 4 m_{G_0}^2$) they are presented **strictly as a massless-limit ($m_{G_0}/M_G \to 0$) approximation** and are **removed from the certified finite-mass and QCD results** (mass corrections are largest near $y = 1$, where the $J = 2$ bound is saturated, and the margin $1419/50000 = 0.02838$ is only about $3\%$ below the trivial value $1$; likewise for full-QCD $\mathcal{T}_{aaaa}^{(2)}$ they omit the massless $2\pi$ cut and sign-indefinite NLO meson-pole shifts). Section 7 gives an idealized cut-free multi-sector toy feasibility witness and six negative controls; all 15 exact-arithmetic checks (`C01`--`C15`) run offline in `verify.py`.

### Scope, Assumptions, and Verified Statements

All derivations in this document are self-contained. Three unrefereed 2026 preprints [1--3] motivate the problem and serve strictly for context and comparison; no proof step uses them as a premise. Every external equation cited is taken from an opened refereed journal source [4--14, 16] (with the opened Les Houches lecture notes [15] used only for standard large-$N$ counting background) or derived directly here; three unopened pre-arXiv classics are noted separately in Section 8. Table 0 separates the standard physical assumptions defining the large-$N$ QCD bootstrap setting, the conditional proved results, the idealized/approximation-only results, and the open parts not carried out here; Section 1.5 gives a per-result prior-art comparison table.

| Category | Item | Where used |
|---|---|---|
| **Standard physical inputs** | (A1) Confinement of 4D $SU(N)$ QCD with fixed $N_f \ge 2$ massless flavors at fixed 't Hooft coupling $\lambda = g_{\mathrm{YM}}^2 N$ and scale $\Lambda_{\mathrm{QCD}}$; asymptotic Hilbert space of color-singlet glueballs and mesons (baryons decouple at mass $O(N)$), standard chiral symmetry breaking $SU(N_f)_L \times SU(N_f)_R \to SU(N_f)_V$ producing $d_\pi = N_f^2 - 1$ massless pions $\pi^a$, and $\eta'$ mass $m_{\eta'}^2 = O(N_f/N)$. | Secs. 1, 2, 4, 5 |
| | (A2) Standard large-$N$ 't Hooft/Witten topological scaling and meromorphicity of leading-order (planar/zero-loop) correlators with discrete positive mass gaps $M > 0$ (massive mesons), $M_G > 0$ (glueballs, lightest $0^{++}$ state $G_0$ of mass $m_{G_0}$). | Secs. 4, 5 |
| | (A3) Fixed-$t$ analyticity and Regge boundedness: $\lvert M^{(1)}(s, u)\rvert = o(\lvert s\rvert)$ at fixed $u$ near $0$ and $\lvert M^{(1)}(s, -s-t)\rvert = o(\lvert s\rvert)$ at fixed $t$ near $0$ (single-subtraction planar Regge bound $\alpha_\rho(0) < 1$); $\lvert \mathcal{T}_{abcd}^{(2)}(s, t, -s-t)\rvert = o(\lvert s\rvert^2)$ and $\lvert \mathcal{T}_{G_0 G_0}(s, t, 4 m_{G_0}^2 - s - t)\rvert = o(\lvert s\rvert^2)$ at fixed $t \le 0$ (Pomeron intercept $\alpha_{\mathbb{P}}(0) < 2$, with Froissart--Martin bound at finite $N$); for $\pi G_0 \to \pi G_0$ at fixed $t$ avoiding $t$-channel poles, $o(\lvert s\rvert^{2k})$ for integer $k$ with $2k > \alpha_0(t) \equiv \max(\alpha_{\mathbb{P}}(t), \alpha_f(t))$ (the leading vacuum-$I=0$ Regge trajectory in the $t$-channel). | Secs. 5, 6 |
| | (A4) Leading-twist perturbative QCD (pQCD) UV asymptotics: $\rho_2^{(TT)}(s) = O(s^0)$, $\rho_0^{(TT)}(s) = O(\ln^{-2} s)$, $F_2(s) = O(s^{-1} \ln^{-1} s)$, $F_0(s) = O(s^{-1} \ln^{-2} s)$ as $\lvert s\rvert \to \infty$ away from the positive real cut, and Phragm\'en--Lindel\"of polynomial boundedness in the cut $s$-plane. | Secs. 2, 6 |
| | (A5) For the *global* ($\Lambda = \infty$) sector-resolved decomposition (Sec. 5.4) and Corollary 6.5, absence of accumulation points and explicit pole isolation/absolute convergence of the infinite sums (not required for the finite-$\Lambda$ pinched-weight FESR formulation of Sec. 5.3). | Secs. 5.4, 6.1, 6.2, 6.5 |
| **Proved conditional results (self-contained)** | Exact tensor projections, Ward identities, $\chi$PT matching, counterterms, and $\rho_0^{(TT)}$ $O(N N_f)$ sign reversal (Props. 2.1--2.2); rotated finite-$N$ linear KKP PSD matrices and saturation constants (Thm. 3.1, Prop. 3.2); four-fold obstruction including $C_1 C_2 = -1$ negative cut, $C_{su}$-odd obstruction for all $N_f \ge 2$, and $T^{\mathrm{opt}}$ (Thms. 4.1, 4.2, 4.4, Props. 4.3, 4.5); pinched-weight double-zero congruence for non-degenerate and $(p,q)$ degenerate multiplets, FESR amplification caveat, and $\pi G_0 \to \pi G_0$ sum rule (Thm. 5.1, Prop. 5.2); reachability $2k \ge p+q$ and dyadic $(K+2)$-shell unboundedness of $b_{2,1}^{(G)}$ vs boundedness of $b_{0,1}^{(G)}$ (Thms. 6.1--6.2); exact-rational single-sector planar pion bounds (Thm. 6.3); and conditional triangle-inequality combinations of separate single-sector bounds depending on unmeasured spectral moments and (A5) (Cor. 6.5). | Secs. 2--6.3, 6.5 (`verify.py` `C01`--`C10`, `C12`--`C13`, `C15`) |
| **Idealized / approximation-only results (excluded from certified QCD bounds)** | Massless-external-leg ($s+t+u=0$), gapped, positive-density STU inequalities $w_{4,4} \le g_{4,0}/21$ and $w_{2,r}/\langle y^2\rangle \le 243/250, 48581/50000$ (Thm. 6.4): strictly an $m_{G_0}/M_G \to 0$ approximation for massive $G_0 G_0 \to G_0 G_0$ ($s+t+u=4 m_{G_0}^2$) and a cut-free, meson-shift-free approximation for $\mathcal{T}_{aaaa}^{(2)}$; **not** a certified finite-mass glueball or full-QCD bound. Also the idealized cut-free multi-sector toy feasibility witness (infinite-spin-tower poles, standalone sample $3 \times 3$ PSD check) in Sec. 7.1. | Secs. 6.4, 7.1 (`verify.py` `C11`, `C14`) |
| **Open / not carried out here** | Joint coupled meson--glueball bootstrap optimization with explicit mixing (e.g. coupled SDP over the $2 \times 2$/$3 \times 3$/$4 \times 4$ matrices, pinched FESRs, $F_J(0)=1$, and $\kappa$); certified massive ($s+t+u=4 m_{G_0}^2$) STU null-constraint bounds for $G_0 G_0 \to G_0 G_0$ (including sub-threshold $0^{++}$ and $2^{++}$ poles); full $O(N^{-2})$ $\mathcal{T}_{aaaa}^{(2)}$ null-constraint bounds retaining the massless $2\pi$/$\eta'\eta'$ cuts and NLO meson-pole shifts; numerical determination of the unmeasured sector-resolved spectral moments and removal of (A5). | Noted in Secs. 5.6, 6.4, 6.5 |

---

## 1. Physical Setup, Conventions, and Tensor Projections

### 1.1 Metric, Kinematics, and Flavor Regime

We work in four-dimensional Minkowski space with mostly-plus signature $\eta_{\mu\nu} = \operatorname{diag}(-1, +1, +1, +1)$ and define $s = -q^2$ for momentum transfer $q^\mu$, so physical timelike energies correspond to $s > 0$ and Euclidean momenta correspond to $Q^2 = -s = q^2 > 0$. The gauge group is $SU(N)$ ($n_g = N^2 - 1$ gluons, $C_A = N$, $C_F = (N^2 - 1)/(2N)$, $T_F = 1/2$, $d_R = N$) coupled to $N_f$ massless fundamental Dirac quarks, with $N_f$ held fixed as $N \to \infty$ at fixed 't Hooft coupling $\lambda = g_{\mathrm{YM}}^2 N$ (and $a_s = \alpha_s/\pi = \lambda/(4\pi^2 N)$).

For $N_f \ge 2$, the $d_\pi = N_f^2 - 1$ massless Goldstone bosons $\pi^a$ ($a = 1, \dots, d_\pi$) transform in the adjoint representation of $SU(N_f)_V$, with Hermitian generators $T^a$ in the fundamental representation normalized by $\operatorname{Tr}(T^a T^b) = \frac{1}{2}\delta^{ab}$ and structure constants
$$
[T^a, T^b] = i f^{abc} T^c, \qquad \{T^a, T^b\} = \frac{1}{N_f}\delta^{ab}\mathbf{1}_{N_f} + d^{abc} T^c,
$$
and Fierz completeness identity $\sum_{a=1}^{d_\pi} T^a_{ij} T^a_{kl} = \frac{1}{2}(\delta_{il}\delta_{jk} - N_f^{-1}\delta_{ij}\delta_{kl})$. We adjoin $T^0 = (2 N_f)^{-1/2} \mathbf{1}_{N_f}$ to form a $U(N_f)$ basis $\{T^A\}_{A=0}^{d_\pi}$ satisfying $\operatorname{Tr}(T^A T^B) = \frac{1}{2}\delta^{AB}$. The pion decay constant uses the convention $f_\pi \approx 92.4\text{ MeV}$ ($\mathcal{L}_2 = -\frac{f_\pi^2}{4}\operatorname{Tr}(\partial_\mu U^\dagger \partial^\mu U)$ with $U = \exp(2 i \pi^a T^a / f_\pi) = \mathbf{1} + \frac{2i}{f_\pi}\pi^a T^a + \cdots$), scaling as $f_\pi^2 = N \hat{f}_\pi^2$ with $\hat{f}_\pi = O(N^0)$.

**Remark 1.1 ($N_f = 1$ and the $\eta'$).** At $N_f = 1$ there are no adjoint massless pions ($d_\pi = 0$); the sole light pseudoscalar is the flavor-singlet $\eta'$, whose mass satisfies $m_{\eta'}^2 = O(1/N)$ via the $U(1)_A$ anomaly (more generally $m_{\eta'}^2 = O(N_f/N)$ for $N_f \ge 2$). In the strictly massless limit $N_f = 1$, $2\to 2$ scattering $\eta'\eta' \to \eta'\eta'$ mixes at $O(1/N)$ with $0^{-+}$ glueballs and has no non-singlet channel. For $N_f \ge 2$, the $\eta'$ does not appear as a pole in $\pi\pi$ or $T_{\mu\nu}$ channels ($0^{-+}$), nor does it create a massless threshold at $s = 0$, but the $\eta'\eta'$ two-meson threshold lies at $s = 4 m_{\eta'}^2 = O(N_f/N) \ll M^2$, constraining the infrared contour radius in Section 5.5.

### 1.2 Stress-Tensor Two-Point Function and Spin Projectors

The symmetric, conserved total QCD energy-momentum tensor is defined on a curved background $g_{\mu\nu}$ by
$$
T^{\mu\nu}(x) = \frac{2}{\sqrt{-g}} \frac{\delta S_{\mathrm{QCD}}}{\delta g_{\mu\nu}(x)}.
$$
On gauge-invariant correlators its gauge-invariant part coincides with the full BRST-invariant tensor and is UV-finite (zero anomalous dimension) [7, 8]. Its momentum-space vacuum two-point function is
$$
\Pi_{\mu\nu,\rho\sigma}(q) = i \int d^4 x\, e^{-i q \cdot x} \langle 0 | \mathrm{T}\{ T_{\mu\nu}(x) T_{\rho\sigma}(0) \} | 0 \rangle.
$$
For $s = -q^2 \neq 0$, define the transverse metric $\theta_{\mu\nu} = \eta_{\mu\nu} + q_\mu q_\nu / s$ (satisfying $q^\mu \theta_{\mu\nu} = 0$, $\theta^\mu{}_\mu = 3$) and the four-dimensional spin-0 and spin-2 projectors
$$
\mathbb{P}^{(0)}_{\mu\nu,\rho\sigma} = \frac{1}{3}\theta_{\mu\nu}\theta_{\rho\sigma}, \qquad
\mathbb{P}^{(2)}_{\mu\nu,\rho\sigma} = \frac{1}{2}(\theta_{\mu\rho}\theta_{\nu\sigma} + \theta_{\mu\sigma}\theta_{\nu\rho}) - \frac{1}{3}\theta_{\mu\nu}\theta_{\rho\sigma}.
$$
They are symmetric under $\mu \leftrightarrow \nu$, $\rho \leftrightarrow \sigma$, and $(\mu\nu) \leftrightarrow (\rho\sigma)$, transverse to $q^\mu$, idempotent ($\mathbb{P}^{(J)} \mathbb{P}^{(J)} = \mathbb{P}^{(J)}$), mutually orthogonal ($\mathbb{P}^{(0)} \mathbb{P}^{(2)} = 0$), and satisfy $\operatorname{tr}\mathbb{P}^{(0)} = 1$, $\operatorname{tr}\mathbb{P}^{(2)} = 5$ (verified exactly in `C01`). Modulo local contact terms polynomial in $q$,
$$
\Pi_{\mu\nu,\rho\sigma}(q) = s^2 \Big[ \mathbb{P}^{(0)}_{\mu\nu,\rho\sigma}\, \Pi_0(s) + \mathbb{P}^{(2)}_{\mu\nu,\rho\sigma}\, \Pi_2(s) \Big] + (\text{contact terms}),
$$
with invariant spectral densities $\rho_J^{(TT)}(s) \equiv \frac{1}{\pi}\operatorname{Im}\Pi_J(s + i0^+) \ge 0$ ($J \in \{0, 2\}$) for $s > 0$. By completeness of intermediate states, a single spin-0 state $S$ ($0^{++}$) or spin-2 state $H_\lambda$ ($2^{++}$, polarization sum $\sum_{\lambda=1}^5 \epsilon^\lambda_{\mu\nu} \epsilon^{\lambda *}_{\rho\sigma} = \mathbb{P}^{(2)}_{\mu\nu,\rho\sigma}\rvert_{s=m_H^2}$) with matrix elements
$$
\langle 0 | T_{\mu\nu}(0) | S(q) \rangle = -\frac{f_S}{\sqrt{3}}\, m_S^2\, \theta_{\mu\nu} = \frac{f_S}{\sqrt{3}}(q^2 \eta_{\mu\nu} - q_\mu q_\nu), \qquad
\langle 0 | T_{\mu\nu}(0) | H_\lambda(q) \rangle = f_H\, m_H^2\, \epsilon^\lambda_{\mu\nu}
$$
contributes $\rho_0^{(TT)}(s) \supset f_S^2 \delta(s - m_S^2)$ and $\rho_2^{(TT)}(s) \supset f_H^2 \delta(s - m_H^2)$, respectively (note $f_S, f_H$ have mass dimension $+1$, so $\rho_J^{(TT)}$ is dimensionless).

Comparing with Zoller and Chetyrkin [8, Eqs. (3.4)--(3.5)], whose tensors are $t_S^{\mu\nu;\rho\sigma} = s^2 \theta^{\mu\nu}\theta^{\rho\sigma} = 3 s^2 \mathbb{P}^{(0)}$ and $t_T^{\mu\nu;\rho\sigma} = 2 s^2 \mathbb{P}^{(2)}$, gives $\Pi_0(s) = 3 C_0^{(S)}(-s)$ and $\Pi_2(s) = 2 C_0^{(T)}(-s)$ up to power corrections and contact terms. Since $Q^2 \frac{d}{dQ^2}[-c \ln(Q^2/\mu^2)] = -c$ corresponds to spectral density $+c$, [8, Eqs. (4.1)--(4.2)] translate to (`C03`)
$$
\rho_2^{(TT),\text{pQCD}}(s) = \frac{n_g}{80\pi^2} + \frac{N N_f}{160\pi^2} + O(a_s), \qquad
\rho_0^{(TT),\text{pQCD}}(s) = \frac{\beta_0^2\, a_s(s)^2\, n_g}{48\pi^2} + O(a_s^3),
$$
where $\beta_0 = \frac{11 N - 2 N_f}{12}$ (note $1/(80\pi^2) = 12/(960\pi^2)$ and $1/(160\pi^2) = 6/(960\pi^2)$, matching the 4D free-vector and free-Dirac Weyl-anomaly $c$-coefficients). Similarly, inserting a free two-pion intermediate state gives the exact $s \to 0^+$ threshold spectral densities (`C03`)
$$
\rho_0^{2\pi}(0^+) = \frac{d_\pi}{96\pi^2}, \qquad \rho_2^{2\pi}(0^+) = \frac{d_\pi}{960\pi^2}.
$$

### 1.3 Pion and Glueball Gravitational Form Factors

For two incoming massless pions $\pi^a(p_1), \pi^b(p_2)$ with $q = p_1 + p_2$, $r = p_1 - p_2$, $s = -q^2 = r^2$, $q \cdot r = 0$, the matrix element of $T_{\mu\nu}$ decomposes orthogonally into pure $J = 2$ and pure $J = 0$ structures as
$$
\langle 0 | T_{\mu\nu}(0) | \pi^a(p_1)\pi^b(p_2) \rangle = \delta^{ab} \left[ \frac{1}{2}\!\left(r_\mu r_\nu - \frac{s}{3}\theta_{\mu\nu}\right) F_2(s) - \frac{s}{3}\theta_{\mu\nu}\, F_0(s) \right].
$$
Since $s \theta_{\mu\nu} = s \eta_{\mu\nu} + q_\mu q_\nu$ is polynomial in momenta and the standard GFF basis reads $\langle 0 | T_{\mu\nu}(0) | \pi^a(p_1)\pi^b(p_2) \rangle = \delta^{ab}[\frac{1}{2} r_\mu r_\nu A(s) + \frac{1}{2}(s \eta_{\mu\nu} + q_\mu q_\nu) D(s)]$, both $F_0(s)$ and $F_2(s)$ are **kinematic-singularity-free** (KSF) and related invertibly to $(A, D)$ by
$$
F_2(s) = A(s), \qquad F_0(s) = -\frac{1}{2}\big(A(s) + 3 D(s)\big) = -\frac{\Theta_\pi(s)}{s}, \qquad D(s) = -\frac{1}{3}\big(F_2(s) + 2 F_0(s)\big),
$$
where $\Theta_\pi(s) \delta^{ab} = \langle 0 | T^\mu{}_\mu(0) | \pi^a(p_1)\pi^b(p_2) \rangle = -s F_0(s) \delta^{ab}$. In the spacelike crossed notation $\langle \pi^b(p') | T_{\mu\nu} | \pi^a(p) \rangle = \delta^{ab}[\frac{1}{2}(t \eta_{\mu\nu} - \Delta_\mu \Delta_\nu)\Theta_1(t) + \frac{1}{2} P_\mu P_\nu \Theta_2(t)]$ with $P = p + p'$, $\Delta = p' - p$, $t = -\Delta^2$ (matching [11, Eq. (5.1)] and [13, Eq. (1)] after converting signature), we have $\Theta_2 = A$ and $\Theta_1 = -D$ (whereas [12, Eqs. (6), (9)] uses $P = (p+p')/2$ and a prefactor giving $\Theta_2 = 4 A$ in its notation). With the real-analytic form factors $F_J^*(s) = F_J(s^*)$ and spectral densities $\rho_J^{(T\pi\pi)}(s) \equiv \frac{1}{\pi}\operatorname{Im} F_J(s + i0^+)$ (real, not sign-definite), defining the on-shell resonance couplings (dimensionless $g_S, g_H$)
$$
\langle \pi^a(p_1)\pi^b(p_2) | \mathcal{T} | S(q) \rangle = g_S m_S \delta^{ab}, \qquad
\langle \pi^a(p_1)\pi^b(p_2) | \mathcal{T} | H_\lambda(q) \rangle = \frac{g_H}{m_H} \epsilon^{\lambda *}_{\mu\nu} r^\mu r^\nu \delta^{ab},
$$
pole factorization yields $F_0(s) \supset \frac{\sqrt{3} f_S g_S m_S}{m_S^2 - s - i0^+}$ and $F_2(s) \supset \frac{2 f_H g_H m_H}{m_H^2 - s - i0^+}$, hence
$$
\rho_0^{(T\pi\pi)}(s) \supset \sqrt{3}\, f_S g_S m_S\, \delta(s - m_S^2), \qquad
\rho_2^{(T\pi\pi)}(s) \supset 2\, f_H g_H m_H\, \delta(s - m_H^2).
$$

For two identical lightest $0^{++}$ glueballs $G_0(p_1), G_0(p_2)$ of mass $m_{G_0}$ ($r^2 = s - 4 m_{G_0}^2 \equiv s \beta(s)^2$, with $\beta(s) = \sqrt{1 - 4 m_{G_0}^2/s}$ for $s > 4 m_{G_0}^2$),
$$
\langle 0 | T_{\mu\nu}(0) | G_0(p_1) G_0(p_2) \rangle = \frac{1}{2}\!\left(r_\mu r_\nu - \frac{s \beta(s)^2}{3}\theta_{\mu\nu}\right) F_2^{(G)}(s) - \frac{s}{3}\theta_{\mu\nu}\, F_0^{(G)}(s),
$$
with $F_2^{(G)}(s) = A_G(s)$ and $F_0^{(G)}(s) = -\frac{1}{2}(\beta(s)^2 A_G(s) + 3 D_G(s)) = -\Theta_G(s)/s$. Note that $F_0^{(G)}(s)$ has a **kinematic pole** $2 m_{G_0}^2 / s$ at $s = 0$ because $\Theta_G(s) = \frac{1}{2}[(s - 4 m_{G_0}^2) A_G(s) + 3 s D_G(s)]$ is the KSF scalar GFF, obeying $\Theta_G(0) = -2 m_{G_0}^2 A_G(0) = -2 m_{G_0}^2$ (for a free massive scalar, $A_G = 1$, $D_G = -1$, giving $\Theta_G(s) = -s - 2 m_{G_0}^2$).

### 1.4 Four-Pion Scattering Amplitude and Flavor Projections

For $\pi^a(p_1)\pi^b(p_2) \to \pi^c(p_3')\pi^d(p_4')$ (equivalently all-incoming $p_1, p_2, p_3 = -p_3', p_4 = -p_4'$ with $s = -(p_1+p_2)^2$, $t = -(p_1-p_3')^2 = -(p_1+p_3)^2$, $u = -(p_1-p_4')^2 = -(p_1+p_4)^2$, $s+t+u = 0$), matching the convention of [4, Eq. (2.1)] extended to all orders in $1/N$, the connected $S$-matrix $S = \mathbf{1} + i(2\pi)^4 \delta^4(P_f - P_i)\mathcal{T}$ reads
$$
\begin{aligned}
\mathcal{T}_{abcd}(s, t, u) &= 4\big[\operatorname{Tr}(T^a T^b T^c T^d) + \operatorname{Tr}(T^a T^d T^c T^b)\big] M(s, u) \\
&\quad + 4\big[\operatorname{Tr}(T^a T^b T^d T^c) + \operatorname{Tr}(T^a T^c T^d T^b)\big] M(s, t) \\
&\quad + 4\big[\operatorname{Tr}(T^a T^c T^b T^d) + \operatorname{Tr}(T^a T^d T^b T^c)\big] M(t, u) \\
&\quad + \delta_{ab}\delta_{cd} D(s; t, u) + \delta_{ac}\delta_{bd} D(t; s, u) + \delta_{ad}\delta_{bc} D(u; s, t),
\end{aligned}
$$
where $M(s, u) = M(u, s)$ and $D(s; t, u) = D(s; u, t)$ (at $N_f = 2$ and $N_f = 3$, Cayley--Hamilton trace identities absorb one linear combination of double-trace tensors into single-trace terms; keeping both explicit treats all $N_f \ge 2$ uniformly, noting $N_f = 2$ reduction $\mathcal{T}_{abcd} = A(s;t,u)\delta_{ab}\delta_{cd} + \text{cyc}$ with $A(s;t,u) = M(s,t) + M(s,u) - M(t,u) + D(s;t,u)$). Notice the $s$-channel forward angle is $\cos\theta_s = 1 + 2t/s$ (with $u = -s - t$, so $\cos\theta_s = -1 - 2u/s$).

Using the $SU(N_f)$ Fierz identity (`C05`), the $s$-channel flavor-singlet amplitude $T^{(\mathbf{1})}(s; t, u) \equiv d_\pi^{-1} \sum_{a,c} \mathcal{T}_{aacc}(s, t, u)$ is (agreeing with [4, Eq. (2.11a)] at $N_f = 2$)
$$
T^{(\mathbf{1})}(s; t, u) = \frac{2 d_\pi}{N_f}\big[M(s, t) + M(s, u)\big] - \frac{2}{N_f} M(t, u) + d_\pi D(s; t, u) + D(t; s, u) + D(u; s, t).
$$
For any single Hermitian generator $T^a$ (e.g. $T^3$ for $\pi^0\pi^0 \to \pi^0\pi^0$), the fully crossing-symmetric elastic amplitude $\mathcal{T}_{aaaa}(s, t, u)$ (no sum on $a$) is
$$
\mathcal{T}_{aaaa}(s, t, u) = 8\operatorname{Tr}\!\big((T^a)^4\big)\big[M(s, t) + M(s, u) + M(t, u)\big] + D(s; t, u) + D(t; s, u) + D(u; s, t).
$$
Note that at $O(N^{-1})$, $D = 0$ and tree-level $\chi$PT gives $\mathcal{T}_{1122} = s/f_\pi^2$, fixing the leading planar Taylor term (`C05`)
$$
M^{(1)}(s, u) \equiv N\, M_{\mathrm{LO}}(s, u) = g_{1,0}^{(1)} (s + u) + g_{2,0}^{(1)} (s^2 + u^2) + g_{2,1}^{(1)} s u + \cdots, \qquad g_{1,0}^{(1)} = \frac{1}{2 \hat{f}_\pi^2},
$$
with Adler zero $M^{(1)}(0, 0) = 0$. The planar partial-wave expansion at fixed $t$ (with $n_J \equiv 16\pi(2J+1)$) is $\operatorname{Im}_s M^{(1)}(s, t) = \sum_{J=0}^\infty n_J \rho_J^{(4\pi),(1)}(s) P_J(1 + 2t/s)$ (equivalently $\operatorname{Im}_s M^{(1)}(s, u) = \sum_{J=0}^\infty n_J \rho_J^{(4\pi),(1)}(s) P_J(1 + 2u/s)$, since $P_J$ carries $\cos\theta_s = 1 + 2u/s$ in the $(a,b,c,d)$ trace [4, Eq. (2.14)]), with $\rho_J^{(4\pi),(1)}(s) \ge 0$ for all $J \ge 0$ (even $J$ from $J^{PC} = \text{even}^{++}$, odd $J$ from $\text{odd}^{--}$). For identical-boson flavor-singlet or $\pi^a\pi^a$ states, only even $J$ contribute, and we define partial waves by
$$
a_J^{(\mathbf{1})}(s) = \frac{1}{32\pi} \int_{-1}^{1} dx\, P_J(x)\, T^{(\mathbf{1})}\!\left(s;\, -\frac{s(1-x)}{2},\, -\frac{s(1+x)}{2}\right), \qquad S_J^{(\mathbf{1})}(s) = 1 + i a_J^{(\mathbf{1})}(s),
$$
so $\operatorname{Im}_s T^{(\mathbf{1})} = \sum_{J\text{ even}} n_J \operatorname{Im} a_J^{(\mathbf{1})}(s) P_J(\cos\theta_s)$, and at leading order $O(N^{-1})$, $\operatorname{Im} a_J^{(\mathbf{1}),\mathrm{LO}}(s) = \frac{4 d_\pi}{N N_f} \rho_J^{(4\pi),(1)}(s)$ for even $J$.

### 1.5 Per-Result Status and Prior-Art Comparison

Table 1.1 classifies every theorem, proposition, and corollary in this document (splitting multi-part statements where statuses differ) using a single status label per row, alongside its actual hypotheses and closest prior art. Unrefereed 2026 preprints [1--3] are cited solely for comparison and are never used as premises.

| Result | Key hypotheses / scope | Status | Closest prior art and relation |
|---|---|---|---|
| Proposition 2.1 | Diffeomorphism invariance; (A4) for subtraction counts | independent re-derivation / rigorous certification of known result | Standard 4D curved-space counterterms and [8, Eqs. (3.4)--(3.5), (4.1)--(4.2)]; 256 tensor components checked in `C01`--`C02` |
| Proposition 2.2 | 1- and 2-loop massless QCD running; (A4) | generalization/refinement | Differentiates $\beta_0^2 a_s^2$ from [8, Eqs. (1.13), (4.2)] to isolate the $O(N N_f)$ sign reversal ($-4/11$ vs. $+42/1331$) |
| Theorem 3.1 | Finite-$N$ unitarity, $T$-invariance, $r$ operators, $m$ channels | generalization/refinement | Real-basis rotation and $(r, m)$ extension of [5, Eq. (3.17)] and [6, Eqs. (6.36), (6.41)] (cf. [1, Sec. 2.2, Eq. (2.16)], unrefereed) |
| Proposition 3.2 | Finite-$N$ unitarity, (A1)--(A2), $N_f \ge 2$ | generalization/refinement | Adapts 4D stress-tensor KKP normalizations [6, Eqs. (6.36), (6.41)] to $SU(N_f)$ $\pi\pi$ singlet in [4, Eq. (2.1)] and $G_0 G_0$ |
| Theorem 4.1 | (A1)--(A2), fixed $N_f \ge 2$, single-scale diagonal congruence | new | Formalizes the $O(N)$ vs. $O(\sqrt{N})$ obstacle from [15, Sec. 3.3] (noted qualitatively in [1, Sec. 5, p. 35] and [3, Sec. 3], unrefereed) |
| Theorem 4.2 | $SU(N_f)$ flavor symmetry, $N_f \ge 3$ | new | Exact Fierz identity giving $-2 < 0$ in $\operatorname{Im}_s D$ for $C_1 C_2 = -1$ two-meson cuts (no counterpart in [1--4]) |
| Proposition 4.3(1) | $SU(N_f)$ $s \leftrightarrow u$ crossing, $N_f \ge 2$ | generalization/refinement | Extends standard $SU(2)$ non-positivity of the $s \leftrightarrow u$-odd combination (cf. [4, Sec. 2]) to all $N_f \ge 2$, including $t = 0$ |
| Proposition 4.3(2) | $SU(N_f)$ traceless normalized generators, $N_f \ge 2$ | independent re-derivation / rigorous certification of known result | Self-contained proof of the classical minimum fourth-moment (sample-kurtosis) bound, applied here to pick $T^{\mathrm{opt}}$ for $\mathcal{T}_{aaaa}$ |
| Theorem 4.4(1) | Two-state propagator model, $m_{G,0}^2 \neq m_{M,0}^2$, (A2) | independent re-derivation / rigorous certification of known result | Standard perturbative $1/N$ two-state mixing under [15, Sec. 3.3], expanded in exact partial fractions for $(\Pi, F, T)$ |
| Theorem 4.4(2) | Two-state propagator model, $m_{G,0}^2 = m_{M,0}^2$, $O(N^{-1/2})$ splitting | new | Explicit $1/\sqrt{N}$ expansion yielding double pole in $F^{(0)}$, triple poles in $\Pi^{(1)}, T^{(2)}$, and $O(N^{\pm 3/2})$ terms |
| Proposition 4.5 | 1-loop $\overline{\mathrm{MS}}$ RG, $m_q = 0$, fixed $N_f$ | restatement of known/textbook result | Fixed-$N_f$ large-$N$ reading of [7, Eqs. (3.9), (4.35)] (cf. quark-only $j_T$ probe in [3, Sec. 3, Eq. (3.33)], unrefereed) |
| Theorem 5.1 | Thm. 3.1, (A1)--(A2); $(p, q)$ local propagator model in (2) | new | Finite-$N$ double-zero matrix congruence killing LO/NLO $\delta, \delta', \mathrm{Pf}$ terms and reducing $(p, q)$ multiplets to PSD simple poles |
| Proposition 5.2 | (A1)--(A3), $2k > \alpha_0(t)$, finite-spin $s$-channel residues, $t > 0$ off poles | new | Cut-free $O(N^{-2})$ $\pi G_0 \to \pi G_0$ fixed-$t$ sum rule (both $t > 2 m_{G_0}^2$ and $0 < t < 2 m_{G_0}^2$ with light-meson LHS move) |
| Theorem 6.1 | (A1)--(A5), $p + r \le 2k$, convergent sector moments | generalization/refinement | Two-sector $J \in \{0, 2\}$ Cauchy--Schwarz reachability, incl. $p_{\min} = 0$ for $\Delta a_{0,0}^{(0)}$ (cf. $J = 1$ in [1, Eqs. (3.10)--(3.11)], unrefereed) |
| Theorem 6.2(1) | Idealized $s+t+u=0$ $(K+2)$-shell $M_{stu}$ model (no uniform-in-$K$ UV $F_2$ bound) | new | Explicit dyadic witness showing $b_{2,1}^{(G)} \sim \sqrt{K} \to \infty$ at fixed $g_{2,0}^{(G)} = 1/2$, $a_{2,1}^{(0)} < 2$, and uniform Adler bound $< 4$ |
| Theorem 6.2(2) | (A1)--(A5); $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$ or finite-$\Lambda$ FESR with UV tail | generalization/refinement | Fractional-moment Adler bound and finite-$\Lambda$ FESR bound (cf. FESR matching in [3, App. C, Eqs. (C.22)--(C.23)], unrefereed) |
| Theorem 6.3(1)--(3) | (A1)--(A3), planar $M^{(1)}$ (single sector; isolated $\rho$ in (2) and 5 certs) | generalization/refinement | Inside the planar pion framework of [4, Eqs. (3.11), (3.16)] and [16, Sec. 4.1, Eq. (4.1)]; closed-form and exact-rational all-spin bounds |
| Theorem 6.3(4) | (A1)--(A3); (A5) for $b_{2,k}^{(M)}$ (not needed for $A_q$) | generalization/refinement | Evaluates the $J = 2$ ratio $(65\ln 2 - 45)/(1 - \ln 2)$ on $M_{su\text{-pole}}$ of [4, Eq. (6.2b)] and substitutes into Thm. 6.1 |
| Theorem 6.4(1) | Idealized gapped $s+t+u=0$ positive-density STU model only | generalization/refinement | Direct $J = 4$ consequence of massless $d = 4$ $n_4$ in [14, Eqs. (2.23), (3.29)]; excluded from certified finite-mass/QCD results |
| Theorem 6.4(2)--(3) | Idealized gapped $s+t+u=0$ positive-density STU model only | generalization/refinement | Exact cubic-discriminant dual from massless $n_4, n_5$ of [14, Eq. (3.29)]; $m_{G_0}/M_G \to 0$ approx. only (cf. [2, Sec. 5, App. F], unrefereed) |
| Corollary 6.5(1)--(4) | Conditional on (A1)--(A5) and unmeasured spectral moments | new | Separate single-sector bounds combined by triangle inequality (no joint mixing computation; excludes Thm. 6.4 factor) |
| Corollary 6.5(5) | Conditional on (A1)--(A5), finite $\Lambda$, and UV tail $\delta F_J^{\mathrm{UV}}(\Lambda)$ | generalization/refinement | Two-sector $F_J(0) = 1$ FESR lower bound adapting the $J = 1$ $b_0 = 1$ mechanism of [1, Sec. 4.2.1, Eqs. (4.7)--(4.8)] (unrefereed) |

---

## 2. Energy-Momentum Ward Identities, Contact Terms, and Low-Energy Theorems

### 2.1 Diffeomorphism Conservation and Pure-Gravity Counterterms

**Proposition 2.1 (Conservation, contact terms, and subtraction count of $\Pi_J$).**
1. In the presence of a background metric $g_{\mu\nu} = \eta_{\mu\nu} + h_{\mu\nu}$, diffeomorphism invariance $\nabla_\mu T^{\mu\nu} = 0$ restricts the local $O(h^2)$ counterterms in the effective action $W[g]$ to the cosmological constant $\int \sqrt{-g}$, the Einstein--Hilbert term $\int \sqrt{-g}\, R$, and two independent $O(q^4)$ curvature-squared terms $\int \sqrt{-g}\, R^2$ and $\int \sqrt{-g}\, C_{\mu\nu\rho\sigma} C^{\mu\nu\rho\sigma}$ (the Gauss--Bonnet density is topological in 4D).
2. The cosmological constant produces $O(q^0)$ seagull contact terms; the Einstein--Hilbert term gives a contact term proportional to $s(\mathbb{P}^{(2)} - 2\mathbb{P}^{(0)})$, which is purely polynomial (quadratic) in $q$ with exact cancellation of the $1/s$ kinematic poles in $\mathbb{P}^{(0)}$ and $\mathbb{P}^{(2)}$ (`C01`).
3. The two $O(q^4)$ counterterms satisfy (`C02`)
$$
4 \frac{\delta^2}{\delta g^{\mu\nu}\delta g^{\rho\sigma}} \int d^4 x \sqrt{-g}\, R^2 \;\longrightarrow\; 24\, s^2\, \mathbb{P}^{(0)}_{\mu\nu,\rho\sigma}, \qquad
4 \frac{\delta^2}{\delta g^{\mu\nu}\delta g^{\rho\sigma}} \int d^4 x \sqrt{-g}\, C^2 \;\longrightarrow\; 4\, s^2\, \mathbb{P}^{(2)}_{\mu\nu,\rho\sigma},
$$
shifting $\Pi_0(s)$ and $\Pi_2(s)$ by independent $s$-independent (and UV-divergent) real constants.

*Proof.* Writing $\theta_{\mu\nu} = \eta_{\mu\nu} + q_\mu q_\nu/s$, the $s^{-2}$ coefficient in $\mathbb{P}^{(2)} - 2\mathbb{P}^{(0)} = \frac{1}{2}(\theta_{\mu\rho}\theta_{\nu\sigma} + \theta_{\mu\sigma}\theta_{\nu\rho}) - \theta_{\mu\nu}\theta_{\rho\sigma}$ is $\frac{1}{2}(1+1) - 1 = 0$, so multiplying by $s$ leaves only $O(q^2)$ polynomials. For $h_{\mu\nu}(x) \propto e^{-iq\cdot x}$, linearized curvature gives $\delta R_{\alpha\beta} = \frac{1}{2}(q^2 h_{\alpha\beta} + q_\alpha q_\beta h - q_\gamma q_\alpha h^\gamma{}_\beta - q_\gamma q_\beta h^\gamma{}_\alpha)$ and $\delta R = q^2 h - q_\alpha q_\beta h^{\alpha\beta} = -s \theta^{\alpha\beta} h_{\alpha\beta}$. Using $\int \sqrt{-g}\, C^2 = \int \sqrt{-g}(2 R_{\alpha\beta} R^{\alpha\beta} - \frac{2}{3} R^2)$ modulo Gauss--Bonnet and taking $4 \delta^2/\delta h^2$ (factor $4 \cdot 2 = 8$ on the symmetric bilinear form) yields $8 s^2 \theta_{\mu\nu}\theta_{\rho\sigma} = 24 s^2 \mathbb{P}^{(0)}$ and $8 s^2 (\frac{1}{4}\cdot 2)(\mathbb{P}^{(2)}) = 4 s^2 \mathbb{P}^{(2)}$; every one of the 256 tensor components matches identically in `C02`. $\square$

Consequently, since $\Pi_{\mu\nu,\rho\sigma}(q)$ carries a prefactor $s^2$ and $\Pi_2(s) \sim \ln(-s)$, **three subtractions** are required for the full tensor $\Pi_{\mu\nu,\rho\sigma}(q)$ (equivalently **one subtraction** for $\Pi_2(s)$ and $\Pi_0(s)$, removing the $C^2$ and $R^2$ counterterms). However, for $J = 0$, because $\rho_0^{(TT)}(s) = O(\ln^{-2} s)$ is integrable against $ds/s$ at infinity, the counterterm-free difference $\Delta \Pi_0(s) \equiv \Pi_0(s) - \Pi_0(-\infty)$ converges with **zero** subtractions on $\Pi_0$ (two subtractions on $s^2 \Pi_0$):
$$
a_{J,p} \equiv \left.\frac{1}{p!}\frac{d^p \Pi_J(s)}{ds^p}\right|_{s=0} = \int_{0^+}^\infty \frac{dx}{x^{p+1}}\, \rho_J^{(TT)}(x) \quad (p \ge 1,\ J \in \{0, 2\}),
$$
and additionally, for the pure-glue leading $O(N^2)$ scalar correlator (which has a mass gap $M_G > 0$ and no $s = 0$ cut),
$$
\Delta a_{0,0}^{(0)} \equiv \Pi_0^{(0)}(0) - \Pi_0^{(0)}(-\infty) = \int_{M_G^2}^\infty \frac{dx}{x}\, \rho_0^{(0)}(x) < \infty.
$$
Note that at finite $N$ (and at $O(N^0)$), $\rho_J^{2\pi}(0^+) > 0$ makes $a_{J,p}$ evaluated at $s = 0$ IR-divergent for all $p \ge 0$; in the $O(N^2)$ and $O(N)$ sectors there is no massless two-pion cut, while at $O(N^0)$ one evaluates derivatives at a Euclidean point $s = -Q_0^2 < 0$ or isolates an IR arc $|s| = \mu_{\mathrm{IR}}^2$ (Section 5.5).

### 2.2 Low-Energy Theorems and Curved-Space $\chi$PT Matching

1. **Poincar\'e Ward identity ($A(0) = 1$).** Because $P^\mu = \int d^3 x\, T^{0\mu}(x)$ generates spacetime translations, the forward matrix element $\langle \pi^b(p) | T_{\mu\nu}(0) | \pi^a(p) \rangle = 2 p_\mu p_\nu \delta^{ab}$ fixes $A(0) = 1$, i.e. $F_2(0) = 1$ (and analogously $A_G(0) = F_2^{(G)}(0) = 1$ for $G_0$).
2. **Trace-anomaly and chiral-limit soft-pion theorem ($D(0) = -1$).** For any single-particle state of mass $m_h$, $\langle h(p) | T^\mu{}_\mu | h(p) \rangle = -2 m_h^2$, giving $\Theta_G(0) = -2 m_{G_0}^2$ for $G_0$ and $\Theta_\pi(0) = 0$ for massless pions. Moreover, matching the curved-space leading-order $\chi$PT action $S_2 = -\frac{f_\pi^2}{4}\int d^4 x \sqrt{-g}\, g^{\mu\nu}\operatorname{Tr}(\partial_\mu U^\dagger \partial_\nu U)$ to $O(p^2)$ fixes $\Theta_\pi(s) = -s + O(s^2)$ (reflecting the unique two-derivative coupling of Goldstone bosons to the background metric, invariant under Weyl rescalings up to the canonical kinetic term; equivalently $\partial_s \Theta_\pi(0) = -1$, matching [11, Eq. (5.2)] and [13, Eq. (23)] in the chiral limit $m_\pi \to 0$). Since $\Theta_\pi(s) = -s F_0(s) = \frac{s}{2}(A(s) + 3 D(s))$, this yields
$$
F_2(0) = 1, \qquad F_0(0) = 1 \qquad \Longleftrightarrow \qquad A(0) = 1, \qquad D(0) = -1.
$$
3. **$O(p^4)$ $\chi$PT curvature couplings ($L_{11}, L_{12}, L_{13}$).** At $O(p^4)$ in the chiral expansion, adding the Donoghue--Leutwyler curvature operators [11, 13]
$$
\mathcal{L}_4^{\mathrm{grav}} = L_{11}\, R \operatorname{Tr}(\partial_\mu U^\dagger \partial^\mu U) + L_{12}\, R^{\mu\nu} \operatorname{Tr}(\partial_\mu U^\dagger \partial_\nu U) + L_{13}\, R \operatorname{Tr}(\chi^\dagger U + U^\dagger \chi)
$$
(where $\chi \propto \mathcal{M}_q = 0$ in the massless limit, so $L_{13}$ drops out identically at $m_q = 0$) and computing $T^{\mu\nu} = \frac{2}{\sqrt{-g}}\frac{\delta(S_2 + S_4)}{\delta g_{\mu\nu}}$ at two-pion level gives (`C02`, verified on all 16 components in both rest and boosted frames; matches [13, Eq. (28)])
$$
\begin{aligned}
F_2(s) &= A(s) = 1 - \frac{2 L_{12}}{f_\pi^2}\, s + O(s^2), \\
F_0(s) &= 1 + \frac{4(3 L_{11} + L_{12})}{f_\pi^2}\, s + O(s^2), \\
D(s) &= -1 - \frac{2(4 L_{11} + L_{12})}{f_\pi^2}\, s + O(s^2).
\end{aligned}
$$
In terms of the large-$N$ (tree-level) Taylor coefficients $F_J(s) = \sum_{k=0}^\infty b_{J,k} s^k$ (with $b_{0,0} = b_{2,0} = 1$), the $O(N)$ scaling of $L_{11}, L_{12}$ cancels against $f_\pi^2 = N \hat{f}_\pi^2$ to give $O(N^0)$ first moments and gravitational mean-squared radii $\langle r^2 \rangle = 6 F'(0)/F(0)$:
$$
b_{2,1} = -\frac{2 L_{12}}{f_\pi^2} = \frac{1}{6}\langle r^2 \rangle_A, \qquad
b_{0,1} = \frac{4(3 L_{11} + L_{12})}{f_\pi^2} = \frac{1}{6}\langle r^2 \rangle_S, \qquad
D'(0) = -\frac{2(4 L_{11} + L_{12})}{f_\pi^2} = -\frac{1}{3}(b_{2,1} + 2 b_{0,1}),
$$
with inverse relations $L_{12} = -\frac{f_\pi^2}{2} b_{2,1}$ and $L_{11} = \frac{f_\pi^2}{12}(b_{0,1} + 2 b_{2,1})$, and second derivatives $A''(0) = 2 b_{2,2}$, $D''(0) = -\frac{2}{3}(b_{2,2} + 2 b_{0,2})$.

### 2.3 UV Asymptotics and Scheme-Dependent Sign of $\rho_0^{(TT)}$ at $O(N N_f)$

In leading-twist pQCD factorization [9, 10, 13], single hard-gluon exchange (with either $T_q$ or $T_g$ inserted on the hard kernel) carries color-and-wavefunction scaling $\alpha_s (C_F/N) f_\pi^2 \sim \lambda \hat{f}_\pi^2 = O(N^0)$ (note that [9, Eqs. (5)--(6)], [10, Eq. (5.6)], and [13, Eqs. (6), (8)] quote the $N = 3$ formulas with $1/N = 1/3$ folded into the numerical prefactor while displaying $C_F$ explicitly), yielding as $Q^2 = -s \to \infty$
$$
A(-Q^2) = O\!\left(\frac{1}{Q^2 \ln(Q^2/\Lambda_{\mathrm{QCD}}^2)}\right), \qquad
D(-Q^2) = -\frac{1}{3} A(-Q^2)\big(1 + O(\alpha_s)\big), \qquad
F_0(-Q^2) = O\!\left(\frac{1}{Q^2 \ln^2(Q^2/\Lambda_{\mathrm{QCD}}^2)}\right),
$$
where the leading $O(\alpha_s)$ term cancels in $F_0 = -\frac{1}{2}(A + 3D)$ and the remainder is governed by the trace anomaly $T^\mu{}_\mu = \frac{\beta(g)}{2g} G^a_{\mu\nu} G^{a\mu\nu}$ (giving $\Theta_\pi(-Q^2) \propto -\beta_0 \alpha_s^2 (C_F/N) f_\pi^2 = O(\ln^{-2} Q^2)$, with $\beta_0 \alpha_s = O(N^0)$). Thus both $F_0(s)$ and $F_2(s)$ fall strictly faster than $1/s$, obeying **unsubtracted** dispersion relations and even the $k = -1$ superconvergence relations:
$$
F_J(s) = \int_{0^+}^\infty \frac{dx}{x - s}\, \rho_J^{(T\pi\pi)}(x), \qquad
\int_{0^+}^\infty \frac{dx}{x}\, \rho_J^{(T\pi\pi)}(x) = 1, \qquad
\int_{0^+}^\infty dx\, \rho_J^{(T\pi\pi)}(x) = 0 \quad (J \in \{0, 2\}).
$$

**Proposition 2.2 (Sign reversal of the $O(N N_f)$ scalar spectral density).** Write $\rho_0^{(TT),\text{pQCD}}(s) = N^2 \rho_0^{(0)}(s) + N N_f \rho_0^{(1)}(s) + O(N^0)$ with $x = N_f/N$ and $L = \ln(s/\mu_0^2)$ (or $\ln(s/\Lambda_{\overline{\mathrm{MS}}}^2)$). The sign of $\rho_0^{(1)}(s)$ at large $s$ depends on which coupling parameter is held $N$-independent (`C03`):
1. **Fixed $\lambda(\mu_0)$** (with $z_0 = \lambda(\mu_0)/(4\pi^2)$ fixed, 1-loop running $\beta_0 a_s(s) = \frac{\beta_0 a_0}{1 + \beta_0 a_0 L}$ and $\beta_0/N = \frac{11 - 2x}{12}$):
$$
\left.\frac{\partial}{\partial x}\big(\beta_0^2 a_s(s)^2\big)\right|_{x=0} = -\frac{4}{11} \frac{(\tfrac{11}{12} z_0)^2}{(1 + \tfrac{11}{12} z_0 L)^3} < 0 \qquad \text{for all } s \ge \mu_0^2,
$$
so the quark-loop contribution to $\rho_0^{(TT),\text{pQCD}}$ is **negative** throughout the perturbative regime (the screening of $\beta_0$ outweighs everything else).
2. **Fixed $\Lambda_{\overline{\mathrm{MS}}}$** (2-loop running $a_s(L) = \frac{1}{\beta_0 L}[1 - \frac{\beta_1}{\beta_0^2}\frac{\ln L}{L} + O(L^{-2})]$ with $\beta_1 = \frac{34 N^2 - 13 N N_f + 3 N_f/N}{48}$, matching [8, Eq. (1.13)]): the $O(L^{-2})$ term $1/L^2$ is $x$-independent, while $\frac{\beta_1}{\beta_0^2} = \frac{3(34 - 13x)}{(11 - 2x)^2} + O(N^{-2})$ satisfies $\left.\frac{d}{dx}\frac{\beta_1}{\beta_0^2}\right|_{x=0} = -\frac{21}{1331}$, so
$$
\left.\frac{\partial}{\partial x}\big(\beta_0^2 a_s(L)^2\big)\right|_{x=0} = +\frac{42}{1331} \frac{\ln L}{L^3} + O(L^{-3}) > 0 \qquad \text{for sufficiently large } s.
$$

*Proof.* Direct differentiation of $(b_0(x) z_0 / (1 + b_0(x) z_0 L))^2$ gives $2 b_0 b_0' z_0^2 / (1 + b_0 z_0 L)^3$; at $x = 0$, $2 b_0'(0)/b_0(0) = 2(-2/12)/(11/12) = -4/11$. For $\frac{3(34 - 13x)}{(11 - 2x)^2}$, the derivative at $x = 0$ is $3[-13(121) - 34(-44)]/11^4 = 3(-77)/11^4 = -21/1331$, and multiplying by $-2$ gives $+42/1331$. $\square$

This already demonstrates that $\rho_0^{(1)}(s)$ cannot be treated as a nonnegative spectral density at fixed $\lambda(\mu_0)$: it mixes the positive $O(N N_f)$ meson spectral density with $O(N_f/N)$ shifts of the $O(N^2)$ glueball continuum and poles (Section 4.2).

---

## 3. Exact Finite-$N$ Linear-in-Spectral-Density Unitarity Matrices

Before taking any $1/N$ expansion, we formulate the exact finite-$N$ unitarity positivity conditions in a basis that is **strictly linear** in the spectral functions, avoiding any premature small-amplitude expansion near narrow Breit--Wigner peaks (where $a_J(s) = O(1)$ even at large $N$).

**Theorem 3.1 (Rotated KKP Gram matrix).** Fix spin $J \in \{0, 2\}$ and center-of-mass energy squared $s > 0$. Consider $r$ Hermitian local spin-$J$ projected operators $\mathcal{O}_1, \dots, \mathcal{O}_r$ and $m$ open two-particle partial-wave channels $\lvert j, \text{in}\rangle, \lvert j, \text{out}\rangle$ ($j = 1, \dots, m$) at fixed total momentum $q$ (with $s = -q^2$) and parity/charge-conjugation $J^{PC} = J^{++}$. Assume time-reversal invariance so that the reduced partial-wave $S$-matrix is symmetric, $\langle i, \text{out} | j, \text{in}\rangle = (S_J)_{ij} = \delta_{ij} + i (a_J)_{ij}$ with $a_J^T = a_J$, and the canonically normalized form factors satisfy $\langle 0 | \mathcal{O}_A | j, \text{in}\rangle = \hat{F}_{A,j}(s)$ and $\langle 0 | \mathcal{O}_A | j, \text{out}\rangle = \hat{F}_{A,j}^*(s)$, with Hermitian two-point spectral matrix $\mathcal{P}_{AB}(s) = \langle 0 | \mathcal{O}_A \mathcal{O}_B^\dagger | 0\rangle_J$ (real symmetric by $T$-invariance). Define the rotated two-particle states
$$
\lvert v_j^{(+)}\rangle = \frac{1}{2}\big(\lvert j, \text{out}\rangle + \lvert j, \text{in}\rangle\big), \qquad
\lvert v_j^{(-)}\rangle = \frac{i}{2}\big(\lvert j, \text{out}\rangle - \lvert j, \text{in}\rangle\big) \qquad (j = 1, \dots, m).
$$
Then the $(r + 2m) \times (r + 2m)$ Gram matrix of $\{\mathcal{O}_A^\dagger \lvert 0\rangle, \lvert v_j^{(+)}\rangle, \lvert v_j^{(-)}\rangle\}$ is real symmetric and positive semidefinite:
$$
\mathcal{M}_J(s) = \begin{pmatrix}
\mathcal{P}_J(s) & \operatorname{Re}\hat{F}_J(s) & \operatorname{Im}\hat{F}_J(s) \\
\operatorname{Re}\hat{F}_J(s)^T & \mathbf{1}_m - \tfrac{1}{2}\operatorname{Im} a_J(s) & \tfrac{1}{2}\operatorname{Re} a_J(s) \\
\operatorname{Im}\hat{F}_J(s)^T & \tfrac{1}{2}\operatorname{Re} a_J(s) & \tfrac{1}{2}\operatorname{Im} a_J(s)
\end{pmatrix} \succeq 0.
$$
In particular, deleting the $\lvert v_j^{(+)}\rangle$ block gives the $(r + m) \times (r + m)$ real symmetric principal submatrix
$$
\mathcal{B}_J(s) = \begin{pmatrix}
\mathcal{P}_J(s) & \operatorname{Im}\hat{F}_J(s) \\
\operatorname{Im}\hat{F}_J(s)^T & \tfrac{1}{2}\operatorname{Im} a_J(s)
\end{pmatrix} \succeq 0,
$$
which is strictly linear in the absorptive parts $(\mathcal{P}_J, \operatorname{Im}\hat{F}_J, \operatorname{Im} a_J)$ and holds for **all** finite $N$ and **all** $s > 0$ (as a positive-semidefinite matrix of distributions when integrated against nonnegative test functions).

*Proof.* Every Gram matrix in a positive-norm Hilbert space is Hermitian PSD (cf. [5, Eq. (3.17)] and [6, Eqs. (6.36), (6.41)] for the unrotated complex $r=m=1$ case). Direct computation of inner products using $\langle i, \text{in} | j, \text{in}\rangle = \langle i, \text{out} | j, \text{out}\rangle = \delta_{ij}$, $\langle i, \text{out} | j, \text{in}\rangle = \delta_{ij} + i a_{ij}$, and $\langle i, \text{in} | j, \text{out}\rangle = \delta_{ij} - i a_{ji}^* = \delta_{ij} - i a_{ij}^*$ gives
$$
\begin{aligned}
\langle 0 | \mathcal{O}_A | v_j^{(+)}\rangle &= \tfrac{1}{2}(\hat{F}_{A,j}^* + \hat{F}_{A,j}) = \operatorname{Re}\hat{F}_{A,j}, &
\langle 0 | \mathcal{O}_A | v_j^{(-)}\rangle &= \tfrac{i}{2}(\hat{F}_{A,j}^* - \hat{F}_{A,j}) = \operatorname{Im}\hat{F}_{A,j}, \\
\langle v_i^{(+)} | v_j^{(+)}\rangle &= \delta_{ij} - \tfrac{1}{2}\operatorname{Im} a_{ij}, &
\langle v_i^{(-)} | v_j^{(-)}\rangle &= \tfrac{1}{2}\operatorname{Im} a_{ij}, \\
\langle v_i^{(+)} | v_j^{(-)}\rangle &= \tfrac{i}{4}(-i a_{ij} - i a_{ij}^*) = \tfrac{1}{2}\operatorname{Re} a_{ij}.
\end{aligned}
$$
All blocks are real and symmetric (using $a_J^T = a_J$). Every principal submatrix of a PSD matrix is PSD, giving $\mathcal{B}_J(s) \succeq 0$. Moreover, if $W(s)$ is any real-valued (or real matrix-valued) smooth weight, the congruence $W(s)\,\mathcal{B}_J(s)\,W(s)^T \succeq 0$ preserves positivity and linearity in the spectral densities. $\square$

Check `C04` verifies both $\mathcal{M}_J \succeq 0$ and $\mathcal{B}_J \succeq 0$ directly on an exact rational $3 \times 3$ symmetric Cayley-transform unitary $S$-matrix truncated to $m = 2$ inelastic channels (plus the elastic rank-1 case).

**Proposition 3.2 (Exact 4D stress-tensor normalizations).** For the single-operator $(r = 1)$ channel $\mathcal{O} = T_{\mu\nu}$ with $\mathcal{P}_J(s) = \rho_J^{(TT)}(s)$ and the two normalized flavor-singlet two-body channels $j = 1$ ($\pi\pi$ singlet, open for $s > 0$) and $j = 2$ ($G_0 G_0$, open for $s > 4 m_{G_0}^2$, velocity $\beta(s) = \sqrt{1 - 4 m_{G_0}^2/s}$):
1. The exact canonically normalized form factors entering $\mathcal{M}_J(s)$ and $\mathcal{B}_J(s)$ are
$$
\hat{F}_{J,\pi}(s) = \sqrt{\alpha_{J,\pi}}\, F_J(s), \qquad
\hat{F}_{J,G}(s) = \sqrt{\alpha_{J,G}(s)}\, F_J^{(G)}(s),
$$
with
$$
\alpha_{0,\pi} = \frac{d_\pi}{96\pi^2}, \qquad \alpha_{2,\pi} = \frac{d_\pi}{960\pi^2}, \qquad
\alpha_{0,G}(s) = \frac{\beta(s)}{96\pi^2}, \qquad \alpha_{2,G}(s) = \frac{\beta(s)^5}{960\pi^2},
$$
and the normalized $2 \times 2$ partial-wave amplitude matrix $a_J(s)$ ($J \in \{0, 2\}$) has entries
$$
a_J^{\pi\pi} = \frac{1}{32\pi}\int_{-1}^{1} dx\, P_J(x)\, T^{(\mathbf{1})}, \qquad
a_J^{\pi G} = \frac{\beta(s)^{1/2}}{32\pi}\int_{-1}^{1} dx\, P_J(x)\, T^{(\mathbf{1})}_{\pi\pi \to G_0 G_0}, \qquad
a_J^{GG} = \frac{\beta(s)}{32\pi}\int_{-1}^{1} dx\, P_J(x)\, T_{G_0 G_0 \to G_0 G_0},
$$
where $T^{(\mathbf{1})}_{\pi\pi \to G_0 G_0} = d_\pi^{-1/2} \sum_{a=1}^{d_\pi} \mathcal{T}_{\pi^a \pi^a \to G_0 G_0} = \sqrt{d_\pi}\, \mathcal{T}_{\pi^1 \pi^1 \to G_0 G_0}$.
2. Hence, for all finite $N$ and all $s > 0$, the $(T, \pi\pi)$ $2 \times 2$ minor of $\mathcal{B}_J(s)$ yields
$$
\rho_0^{(TT)}(s) \cdot \frac{n_0 \operatorname{Im} a_0^{(\mathbf{1})}(s)}{\pi} \ge \frac{d_\pi}{3}\big(\rho_0^{(T\pi\pi)}(s)\big)^2, \qquad
\rho_2^{(TT)}(s) \cdot \frac{n_2 \operatorname{Im} a_2^{(\mathbf{1})}(s)}{\pi} \ge \frac{d_\pi}{6}\big(\rho_2^{(T\pi\pi)}(s)\big)^2,
$$
which reduce (canceling $d_\pi$) on normalized spectral densities to the exact $O(1)$ saturation constants:
   - **Meson sector** (writing $\rho_J^{(1)} = \rho_J^{(TT)}/(N N_f)$ and $M = N^{-1} M^{(1)}$, where $\operatorname{Im} a_J^{(\mathbf{1}),\mathrm{LO}} = \frac{4 d_\pi}{N N_f}\rho_J^{(4\pi),(1)}$):
$$
\rho_{0,M}^{(1)} \cdot \frac{n_0 \rho_0^{(4\pi),(1)}}{\pi} \ge \frac{1}{12}\big(\rho_{0,M}^{(T\pi\pi)}\big)^2, \qquad
\rho_{2,M}^{(1)} \cdot \frac{n_2 \rho_2^{(4\pi),(1)}}{\pi} \ge \frac{1}{24}\big(\rho_{2,M}^{(T\pi\pi)}\big)^2,
$$
   where both $N$ and $N_f$ cancel identically.
   - **Glueball sector** (writing $\rho_J^{(0)} = \rho_J^{(TT)}/N^2$ and $\rho_J^{(G),(2)} \equiv N^2 d_\pi^{-1} \operatorname{Im} a_J^{(\mathbf{1})}$ on an isolated glueball support, equivalently $\rho_J^{(D),(2)} = N^2 \rho_J^{(D)}$ from $D(s;t,u)$ or $\mathcal{T}_{aaaa}$):
$$
\rho_{0,G}^{(0)} \cdot \frac{n_0 \rho_{0,G}^{(D),(2)}}{\pi} \ge \frac{1}{3}\big(\rho_{0,G}^{(T\pi\pi)}\big)^2, \qquad
\rho_{2,G}^{(0)} \cdot \frac{n_2 \rho_{2,G}^{(D),(2)}}{\pi} \ge \frac{1}{6}\big(\rho_{2,G}^{(T\pi\pi)}\big)^2.
$$
   - **Pure-glue $(T, G_0 G_0)$ sector** (for $s > 4 m_{G_0}^2$, with $\rho_J^{(TGG)} = \pi^{-1}\operatorname{Im} F_J^{(G)}$ and $\operatorname{Im} T_{G_0 G_0} = \sum_{J\text{ even}} n_J \beta(s)^{-1} \operatorname{Im} a_J^{GG} P_J$):
$$
\rho_{0,G}^{(0)} \cdot \frac{n_0 \operatorname{Im} a_0^{GG,(2)}}{\pi} \ge \frac{\beta(s)}{3}\big(\rho_{0,G}^{(TGG)}\big)^2, \qquad
\rho_{2,G}^{(0)} \cdot \frac{n_2 \operatorname{Im} a_2^{GG,(2)}}{\pi} \ge \frac{\beta(s)^5}{6}\big(\rho_{2,G}^{(TGG)}\big)^2.
$$

*Proof.* Inserting a free two-pion state ($F_0 = F_2 = 1$) into $\rho_J^{(TT)}$ gives $\rho_0^{2\pi} = \frac{1}{2\pi}\cdot\frac{1}{2}\cdot\frac{1}{8\pi} d_\pi \cdot \frac{1}{3} = \frac{d_\pi}{96\pi^2} = \alpha_{0,\pi}$ and $\rho_2^{2\pi} = \frac{d_\pi}{32\pi^2}\cdot\frac{1}{30} = \frac{d_\pi}{960\pi^2} = \alpha_{2,\pi}$ (since $(r_\mu r_\nu - \frac{s}{3}\theta_{\mu\nu})^2/4 = s^2/6 = 5 \cdot s^2/30$ and $\operatorname{tr}\mathbb{P}^{(2)} = 5$). For massive $G_0 G_0$ ($d_\pi \to 1$), phase space brings $\beta(s)$ and $r^4 = s^2 \beta(s)^4$ brings $\beta(s)^4$ for $J = 2$, giving $\alpha_{0,G} = \beta/(96\pi^2)$ and $\alpha_{2,G} = \beta^5/(960\pi^2)$. Independent cross-check via single-resonance elastic Breit--Wigner exchange: a $0^{++}$ state $S$ of mass $m_S$ with partial width $\Gamma_S = \frac{d_\pi g_S^2 m_S}{32\pi}$ gives $a_0^{(\mathbf{1})} = \frac{2 m_S \Gamma_S}{m_S^2 - s - i m_S \Gamma_S}$ ($\lvert S_0\rvert = 1$), $\rho_0^{(TT)} / \lvert F_0\rvert^2 = \frac{m_S \Gamma_S/\pi}{3 g_S^2 m_S^2} = \frac{d_\pi}{96\pi^2} = \alpha_{0,\pi}$, and $\rho_0^{(TT)} \cdot \frac{1}{2}\operatorname{Im} a_0^{(\mathbf{1})} = \alpha_{0,\pi}(\operatorname{Im} F_0)^2$ identically; a $2^{++}$ state $H$ with $\Gamma_H = \frac{d_\pi g_H^2 m_H}{240\pi}$ gives $a_2^{(\mathbf{1})} = \frac{2 m_H \Gamma_H}{m_H^2 - s - i m_H \Gamma_H}$ ($\lvert S_2\rvert = 1$) and exact saturation $\rho_2^{(TT)} \cdot \frac{1}{2}\operatorname{Im} a_2^{(\mathbf{1})} = \alpha_{2,\pi}(\operatorname{Im} F_2)^2$. Using $n_0 = 16\pi$, $n_2 = 80\pi$, and $\operatorname{Im} F_J = \pi \rho_J^{(T\pi\pi)}$ yields $16 \cdot 2 / 96 = 1/3$ and $80 \cdot 2 / 960 = 1/6$; dividing by $4$ in the meson sector (for a $U(N_f)$ nonet coupled via $\lambda_0 m_0 \operatorname{Tr}(\Pi^2 \Phi)$, $g_{M^0\pi\pi} = \lambda_0/\sqrt{2 N_f}$, contributing $(N_f/4) g_{M^0\pi\pi}^2 m_0^2/(m_0^2 - s)$ to $M(s, u)$ in the convention of Section 1.4) yields $1/12$ and $1/24$, with exact equality for a single resonance (`C04`). Note that the elastic $\pi^a\pi^a \to \pi^a\pi^a$ channel satisfies the same glueball inequalities because $\operatorname{Res}_{s=m_G^2} \mathcal{T}_{aaaa} = \operatorname{Res}_{s=m_G^2} D(s;t,u) = d_\pi^{-1} \operatorname{Res}_{s=m_G^2} T^{(\mathbf{1})}$ and $d_\pi \to 1$ in both $\alpha_{J, \pi^a\pi^a}$ and $a_J^{(aaaa)}$. $\square$

---

## 4. Exact $1/N$ Power Counting and the Four-Fold Obstruction

### 4.1 $(N, N_f)$ Scaling Table (Fixed $N_f \ge 2$)

Standard 't Hooft/Witten counting for planar and subleading topologies [15, Sec. 3.3] fixes the bare scalings (with $T_{\mu\nu} = T_g(\mu) + T_q(\mu)$ and flavor-singlet normalized meson $M^0$ carrying $T^0 = \mathbf{1}/\sqrt{2 N_f}$):

| Observable / Coupling | Scaling (fixed $N_f$, $\lambda$) | Notes / Leading topology |
|---|---|---|
| $f_\pi$, $f_{M^0}$, $\langle 0 \rvert T_g(\mu) \lvert M^0 \rangle$, $\langle 0 \rvert T_q(\mu) \lvert M^0 \rangle$ | $N^{1/2}$ ($f_{M^0} \sim \sqrt{N N_f}$) | Disk with one operator insertion |
| $f_G$, $\langle 0 \rvert T_g(\mu) \lvert G \rangle$ | $N^1$ | Sphere with one gluon operator |
| $\langle 0 \rvert \bar{T}_q(\mu) \lvert G \rangle$ (traceless $J=2$) | $N^0 N_f$ | Disk with one glueball & $T_q$ ($\gamma_{qg} \sim N_f/N$) |
| $g_{M^0 \pi\pi}$, $g_{G\pi\pi}$, $g_{GGG}$, $g_{M^0 GG}$ | $(N N_f)^{-1/2}$, $N^{-1}$, $N^{-1}$, $N^{-3/2} N_f^{1/2}$ | Disk; disk + $G$; sphere; disk + $2G$ |
| Meson--glueball mass mixing $\langle G \rvert \mathcal{L} \lvert M^0 \rangle$ | $\kappa \sqrt{N_f / N}$ | Disk with one $G$ and one $M^0$ |
| Decay widths $\Gamma_M$, $\Gamma_G$ | $O(N_f/N)$, $O((1 + d_\pi)/N^2)$ | $M \to MM$; $G \to GG$ ($N^{-2}$) and $G \to MM$ ($d_\pi/N^2$) |
| $\Pi_J^{(TT)} = N^2 \Pi_J^{(0)} + N N_f \Pi_J^{(1)} + O(N^0)$ | $G$: $N^2$; $M^0$: $N N_f$; $2\pi$: $N^0 d_\pi$ | $\Pi_J^{(0)}, \Pi_J^{(1)}$ meromorphic; $2\pi$ cut at $N^0$ |
| $\langle \bar{T}_q(\mu) \bar{T}_q(\mu) \rangle$ | $M^0$: $N N_f$; $G$: $N^0 N_f^2$ | Glueball-free at leading order $O(N N_f)$ |
| $F_J(s)$ ($\langle 0 \rvert T_{\mu\nu} \lvert \pi\pi \rangle$) | $G$: $N^0$; $M^0$: $N^0$; $2\pi$ cut: $N^{-1}$ | Both $G$ and $M^0$ enter at leading $O(N^0)$ |
| $F_J^{(G)}(s)$ ($\langle 0 \rvert T_{\mu\nu} \lvert G_0 G_0 \rangle$) | $G$: $N^0$; $M^0$: $N^{-1}$ | Glueball-dominated at leading $O(N^0)$ |
| $\mathcal{T}_{abcd}$: $M(s,u)$ and $D(s;t,u)$ | $M = N^{-1} M^{(1)} + O(N^{-2})$; $D = O(N^{-2})$ | $G$ poles and $2$-meson cuts enter at $O(N^{-2})$ |
| $\mathcal{T}_{G_0 G_0 \to G_0 G_0}$ and $\mathcal{T}_{\pi\pi \to G_0 G_0}$ | $O(N^{-2})$ (both $G$-dominated) | $M^0$ pole in $G_0 G_0$ is $O(N^{-3})$, in $\pi\pi \to G_0 G_0$ is $O(N^{-2})$ |
| $\mathcal{T}_{\pi G_0 \to \pi G_0}$ | $O(N^{-2})$ (strictly meromorphic) | $s=0$ pion pole + heavy mesons; $t$-channel $G, M^0$; $2\pi$ loop is $O(N^{-3})$ |

Note carefully: $\Gamma_G = O((1 + d_\pi)/N^2) = O(N^{-2})$ at fixed $N_f$ (each of $d_\pi = N_f^2 - 1$ pion pairs contributes $g_{G\pi\pi}^2 \sim N^{-2}$, plus $G \to GG$ at $N^{-2}$), so glueball widths do **not** appear in $\Pi_J^{(1)}$ at $O(N N_f)$, whereas meson widths $\Gamma_M = O(N_f/N)$ **do** appear in $T^{(\mathbf{1}),(2)}$ at $O(N^{-2})$ (and in $\mathcal{T}_{\pi\pi \to \pi\pi}$ as the two-meson cut at $O(N^{-2})$). Also note $\langle 0 \rvert T_g(\mu) \lvert M^0 \rangle = O(\sqrt{N N_f})$ is **not** suppressed relative to $\langle 0 \rvert T_q(\mu) \lvert M^0 \rangle$, because gluons carry an $O(1)$ fraction of a meson's momentum (Proposition 4.5).

### 4.2 Obstruction 1: Leading-Order Single-Scale Decoupling

**Theorem 4.1 (LO decoupling obstruction).** Let $\mathcal{B}_J^{(2)}(s)$ be the $2 \times 2$ $(T, \pi\pi)$ spectral matrix, whose leading-order entries scale as $\operatorname{diag}(N^2, N^{-1})$ with off-diagonal $O(N^0)$. For any real congruence $D = \operatorname{diag}(N^\alpha, N^\beta)$ keeping both diagonal entries bounded as $N \to \infty$ (i.e. $2 + 2\alpha \le 0$ and $-1 + 2\beta \le 0$), the off-diagonal entry satisfies $\alpha + \beta \le -\frac{1}{2}$, so the leading-order $(N \to \infty)$ limit is strictly block-diagonal and decouples $F_J$ completely. Equivalently, the naive Cauchy--Schwarz bound gives $\lvert \rho_J^{(T\pi\pi)} \rvert \lesssim \sqrt{N^2 \cdot N^{-1}} = O(N^{1/2})$, which is vacuous for an $O(N^0)$ quantity. Adding the $G_0 G_0$ channel to form the $3 \times 3$ matrix $(T, \pi\pi, G_0 G_0)$ with leading diagonal scaling $(N^2, N^{-1}, N^{-2})$ and $D = \operatorname{diag}(N^\alpha, N^\beta, N^\gamma)$ yields $\alpha \le -1$, $\beta \le \frac{1}{2}$, $\gamma \le 1$, so $\alpha + \gamma \le 0$ (retaining $(T, G_0 G_0)$ at $O(1)$) while $\alpha + \beta \le -\frac{1}{2}$ still decouples $(T, \pi\pi)$ at leading order, leaving both meson residues $\hat{f}_M$ and (whenever $g_{G G_0 G_0} = 0$) glueball residues $g_{G\pi\pi}$ unconstrained (`C06`).

*Proof.* Adding $\frac{1}{2}(2 + 2\alpha \le 0)$ and $\frac{1}{2}(-1 + 2\beta \le 0)$ directly gives $\alpha + \beta \le -\frac{1}{2}$. $\square$

### 4.3 Obstruction 2: NLO Sign-Indefiniteness, Double Poles, Negative Cuts, and IR Logarithms

To obtain $O(1)$ bounds on both sectors, one must access $\Pi_J^{(1)}$ at $O(N N_f)$ (for mesons) and $\mathcal{T}_{\pi\pi}^{(2)}$ at $O(N^{-2})$ (for glueballs). Unlike LO spectral densities, these subleading terms are **not** nonnegative distributions:

1. **Unsigned $\delta$ and $\delta'$ terms in $\Pi_J^{(1)}$:** Expanding a glueball pole $\frac{N^2(\hat{f}_G + N^{-1} \delta f_G)^2}{m_{G,0}^2 + N^{-1} \delta m_G^2 - s - i0^+}$ in $1/N$ yields, in addition to the nonnegative meson poles $\hat{f}_{M,\mathrm{phys}}^2 \delta(s - m_M^2)$ (and $O(N_f)$ factors), an unsigned shift $2 \hat{f}_G \delta f_G \delta(s - m_{G,0}^2)$ and a sign-indefinite dipole derivative $-\hat{f}_G^2 \delta m_G^2 \delta'(s - m_{G,0}^2)$ at every LO glueball mass (specifically, differentiating $\frac{1}{m^2 - s - i0^+} = \mathcal{P}\frac{1}{m^2 - s} + i\pi \delta(s - m^2)$ with respect to $s$ gives $\frac{1}{(m^2 - s - i0^+)^2} = \frac{d}{ds}\mathcal{P}\frac{1}{m^2 - s} + i\pi \delta'(s - m^2)$, hence $\frac{1}{\pi}\operatorname{Im} \frac{-c}{(m^2 - s - i0^+)^2} = -c\, \delta'(s - m^2)$, consistent with $\langle \delta(s - m^2 - \epsilon \delta m^2), \phi \rangle = \phi(m^2) + \epsilon \delta m^2 \phi'(m^2) = \langle \delta(s - m^2) - \epsilon \delta m^2 \delta'(s - m^2), \phi \rangle$).
2. **Unsigned $\delta$, $\delta'$, and Hadamard finite-part $\mathrm{Pf}(s - m_M^2)^{-2}$ terms in $\operatorname{Im} T^{(\mathbf{1}),(2)}$:** Expanding a meson Breit--Wigner pole $\frac{N^{-1}(\hat{r}_M + N^{-1} \delta \hat{r}_M)}{m_{M,0}^2 + N^{-1}(\delta m_M^2 - i m_{M,0} \gamma_M) - s}$ (with $\hat{r}_M, \delta \hat{r}_M = O(1)$ and $\Gamma_M = N^{-1}\gamma_M > 0$) yields at $O(N^{-2})$ (i.e. in the coefficient of $N^{-2}$)
$$
\frac{1}{\pi}\operatorname{Im}\left[\frac{i \hat{r}_M m_{M,0} \gamma_M}{(m_{M,0}^2 - s - i0^+)^2}\right] = \frac{\hat{r}_M m_{M,0} \gamma_M}{\pi}\, \mathrm{Pf}\frac{1}{(s - m_{M,0}^2)^2}
$$
in addition to unsigned $\delta(s - m_{M,0}^2)$ and $\delta'(s - m_{M,0}^2)$ terms. The Hadamard distribution $\mathrm{Pf}(s - m_{M,0}^2)^{-2} = -\frac{d}{ds}\mathcal{P}\frac{1}{s - m_{M,0}^2}$ integrates to a **negative** value against constant test functions on intervals containing $m_{M,0}^2$, and is strictly positive for $s \neq m_{M,0}^2$ (reproducing the wings of the finite-width resonance).
3. **Massless two-pion cut and IR-log divergence:** At $O(N^{-2})$, one-loop two-pion scattering starts at $s = 0$ with $\operatorname{Im} \mathcal{T}_{abcd}^{(2)}(s, 0, -s) = O(s^2 / \hat{f}_\pi^4)$ as $s \to 0^+$ by elastic unitarity from the $O(s/f_\pi^2)$ tree-level amplitude (cf. the analogous $O(s^2/f_\pi^2)$ two-pion cut of $\operatorname{Im}\Theta_\pi$ in [13, Eq. (29)] in the chiral limit). Consequently, the twice-subtracted dispersion integral $\int_0^\infty \frac{dx}{x^3} \operatorname{Im}\mathcal{T}^{(2)}(x, 0)$ diverges **logarithmically** at $x = 0$, and the two-$\eta'$ cut opens at $s = 4 m_{\eta'}^2 = O(N_f/N)$. One must therefore keep a finite infrared arc $\lvert s\rvert = \mu_{\mathrm{IR}}^2$ with $4 m_{\eta'}^2 \ll \mu_{\mathrm{IR}}^2 \ll M^2$ (Section 5.5).
4. **Non-positivity of the double-trace amplitude $D(s; t, u)$ for $N_f \ge 3$:** One might attempt to isolate glueballs by taking the double-trace coefficient $D(s; t, u)$ directly, since meson poles at $O(N^{-1})$ sit in $M(s, u)$. This fails at $O(N^{-2})$ on the two-meson cut.

**Theorem 4.2 (Negative $C_1 C_2 = -1$ two-meson cut in $D$).** Consider an intermediate state of two adjoint mesons $X^c Y^d$ with opposite charge conjugation $C_X C_Y = -1$ (for instance $b_1 \pi$ in $J^{PC} = 0^{++}$ or $\rho \pi$ in $J^{PC} = 2^{++}$), which couples to $\pi^a \pi^b$ via $\sum_e d^{abe} f^{cde}$ (nonvanishing for $N_f \ge 3$). Its exact $SU(N_f)$ flavor factor in $\operatorname{Im}_s \mathcal{T}_{abxg}$ is (`C05`)
$$
B_{ab,xg} \equiv \sum_{c,d,e,y=1}^{d_\pi} d^{abe} f^{cde} d^{xgy} f^{cdy} = 2 N_f \operatorname{Tr}\!\big(\{T^a, T^b\}\{T^x, T^g\}\big) - 2\, \delta_{ab}\delta_{xg}.
$$
Thus the double-trace term enters $\operatorname{Im}_s D(s; t, u)$ with a **strictly negative** coefficient $-2 < 0$ for every $N_f \ge 3$ (while the $s$-channel singlet projection vanishes: $d_\pi^{-1} \sum_{a,x} B_{aa,xx} = 2 N_f (d_\pi/N_f) - 2 d_\pi = 0$).

*Proof.* Using $\sum_{c,d} f^{cde} f^{cdy} = C_A \delta_{ey} = N_f \delta_{ey}$, $d^{abe} = 2\operatorname{Tr}(\{T^a, T^b\} T^e)$, and the Fierz identity $\sum_e T^e_{ij} T^e_{kl} = \frac{1}{2}(\delta_{il}\delta_{jk} - N_f^{-1}\delta_{ij}\delta_{kl})$ together with $\operatorname{Tr}(\{T^a, T^b\}) = \delta_{ab}$ gives $\sum_e d^{abe} d^{xge} = 2\operatorname{Tr}(\{T^a, T^b\}\{T^x, T^g\}) - \frac{2}{N_f}\delta_{ab}\delta_{xg}$. Multiplying by $N_f$ yields $B_{ab,xg}$. Note that for $N_f = 2$, $d^{abe} = 0$ identically and $\{T^a, T^b\} = \frac{1}{2}\delta_{ab}\mathbf{1}_2$, giving $0$; for $N_f = 3$, $B_{33,66} = -\frac{1}{2} < 0$; for $N_f \ge 4$ and disjoint-block generators $T^a, T^x$ with $T^a T^x = 0$, $B_{aa,xx} = -2 < 0$. $\square$

Hence the glueball-sector dispersion relation must be formulated on a **physical elastic amplitude** (such as $\mathcal{T}_{aaaa}$ or a nonnegative combination of $s$-channel irreps $T^{(I)}$), where unitarity guarantees $\operatorname{Im}_s \ge 0$ for all finite $N$ (the $-2$ in $D$ is cancelled by the NLO single-trace amplitude $M^{(2)}$).

**Proposition 4.3 (No positive $s \leftrightarrow u$-odd combination; optimal elastic channel $T^{\mathrm{opt}}$).**
1. Fix $t = -(p_1 - p_3')^2$ and decompose $\mathcal{T}_{abcd} = \sum_I M_I(s, t, u) P^{(I)}_{ab,cd}$ into $s$-channel $SU(N_f)$ irreps $I \in \operatorname{Sym}^2(\mathbf{adj}) \oplus \Lambda^2(\mathbf{adj})$ (with $M_I$ carrying positive absorptive part in the forward limit $t = 0$, $u = -s$). For **every** $N_f \ge 2$, there is **no** nonzero nonnegative real vector $v = (v_I \ge 0)$ such that $F_-(s, t, u) \equiv \sum_I v_I M_I(s, t, u)$ is odd under $s \leftrightarrow u$ crossing ($F_-(u, t, s) = -F_-(s, t, u)$), even when restricted strictly to $t = 0$ (`C05`).
2. Among single-flavor fully crossing-symmetric elastic amplitudes $\mathcal{T}_{aaaa}(s, t, u)$ ($\operatorname{Tr} T^a = 0$, $\operatorname{Tr}((T^a)^2) = \frac{1}{2}$), every choice has unit glueball coefficient $+1$ on $D(s; t, u)$, while the single-trace background coefficient $8\operatorname{Tr}((T^a)^4)$ is minimized by a balanced diagonal generator $T^{\mathrm{opt}}$ with $p = \lfloor N_f/2\rfloor$ equal positive eigenvalues and $N_f - p$ equal negative eigenvalues, attaining (`C05`)
$$
\min_{T^a} \operatorname{Tr}\!\big((T^a)^4\big) = \begin{cases}
\dfrac{1}{4 N_f}, & N_f \text{ even}, \\[8pt]
\dfrac{N_f^2 + 3}{4 N_f (N_f^2 - 1)}, & N_f \text{ odd},
\end{cases}
$$
which equals $\frac{1}{8}$ (matching $T^3$) for $N_f \in \{2, 3\}$ and is strictly smaller than $\frac{1}{8}$ for all $N_f \ge 4$ (reducing the $O(N^{-1})$ single-trace background coefficient $8\operatorname{Tr}((T^a)^4)$ from $1$ to $2/N_f$ for even $N_f$ and $\frac{2(N_f^2+3)}{N_f(N_f^2-1)}$ for odd $N_f$, matching the $2/N_f$ single-trace coefficient of $T^{(\mathbf{1})}/d_\pi$ while preserving full $s \leftrightarrow t \leftrightarrow u$ crossing symmetry).

*Proof.* For (1), evaluate $F_-$ on two manifestly crossing-symmetric double-trace amplitudes. First take $D(x; y, z) = 1$, so $\mathcal{T}_{abcd} = \delta_{ab}\delta_{cd} + \delta_{ac}\delta_{bd} + \delta_{ad}\delta_{bc}$. Contracting with $P^{(I)}_{ab,cd}$ gives $M_{\mathbf{1}} = d_\pi + 2$, $M_I = 2$ for $I \in \operatorname{Sym}^2(\mathbf{adj}) \setminus \{\mathbf{1}\}$, and $M_I = 0$ for $I \in \Lambda^2(\mathbf{adj})$. Since this amplitude is $s \leftrightarrow u$-even, oddness of $F_-$ gives $(d_\pi + 2) v_{\mathbf{1}} + 2 \sum_{I \in \operatorname{Sym}^2 \setminus \{\mathbf{1}\}} v_I = 0$, forcing $v_I = 0$ for all $I \in \operatorname{Sym}^2(\mathbf{adj})$ (already killing $v_{\mathbf{1}}$). Next take $D(x; y, z) = x^2$ at $t = 0$ ($u = -s$); for every $I \in \Lambda^2(\mathbf{adj})$, $P^{(I)}_{ab,dc} = -P^{(I)}_{ab,cd}$ gives $M_I(s, 0, -s) = t^2 - u^2 = -s^2$, which is even in $s$. Oddness of $F_-(s, 0, -s) = -(\sum_{I \in \Lambda^2} v_I) s^2$ forces $\sum_{I \in \Lambda^2} v_I = 0$, hence $v_I = 0$ for all $I \in \Lambda^2(\mathbf{adj})$. (At $O(N^{-1})$, the Adler--Weisberger sum rule evades this only because exotic irreps like $I = 2$ have vanishing absorptive part; at $O(N^{-2})$, the two-pion cut populates all irreps, so only $s \leftrightarrow u$-even, twice-subtracted dispersion relations with $q \ge 2$ even remain strictly positive in the glueball sector.) For (2), minimizing $S_4 = \sum_{i=1}^{N_f} \lambda_i^4$ on the compact set $\sum \lambda_i = 0$, $S_2 = \sum \lambda_i^2 = \frac{1}{2}$ by Lagrange multipliers gives $4\lambda_i^3 - 2\mu \lambda_i - \nu = 0$, so at a global minimum the eigenvalues take at most three distinct values $\alpha < \beta < \gamma$ with $\alpha + \beta + \gamma = 0$. For $N_f$ even, Cauchy--Schwarz gives $S_4 \ge S_2^2 / N_f = \frac{1}{4 N_f}$, attained with equal multiplicities $(N_f/2, N_f/2)$. For $N_f = 3$, $\alpha + \beta + \gamma = 0$ implies $S_4 = \frac{1}{2} S_2^2 = \frac{1}{8}$ identically. For odd $N_f \ge 5$, if three distinct roots occur, the middle root satisfies $12\beta^2 - 2\mu = 4(\beta - \alpha)(\beta - \gamma) < 0$, so second-order minimality along a zero-sum, zero-first-variation pair perturbation restricts the multiplicity of the middle root to $1$ (if it had multiplicity $\ge 2$, shifting two copies by $\pm \epsilon$ preserves $\sum \lambda_i$ to all orders and $S_2$ to $O(\epsilon)$ while decreasing the Lagrangian by $O(\epsilon^2)$). Writing the multiplicities as $(p, 1, q)$ with $1 \le p \le q$ and $p + q + 1 = N_f$, solving $p\alpha + \beta + q\gamma = 0$ with $\alpha + \beta + \gamma = 0$ yields (up to a positive scale) $(\alpha, \beta, \gamma) = (-(q-1),\, q-p,\, p-1)$. Since $\gamma - \beta = 2p - q - 1$, the assumed strict ordering $\alpha < \beta < \gamma$ immediately eliminates $q \ge 2p - 1$, leaving only $q \le 2p - 2$ (equivalently $x = p - 1 > d = q - p \ge 0$). On this range, the polynomial identity $(N_f - 1) S_4 - S_2^2 = d^2(d + 2x)(d^2 x + 2 d^2 + 3 d x^2 + 2 d x + 2 x^3 + 2 x^2) \ge 0$ gives $\operatorname{Tr}((T^a)^4) = \frac{S_4}{4 S_2^2} \ge \frac{1}{4(N_f - 1)} > \frac{N_f^2 + 3}{4 N_f(N_f^2 - 1)}$ because $N_f(N_f + 1) = N_f^2 + N_f > N_f^2 + 3$ for $N_f \ge 4$. Thus the global minimum takes exactly two distinct values with multiplicities $(p, q)$ ($p + q = N_f$, $p a = q b$, $p a^2 + q b^2 = \frac{1}{2}$), giving $S_4 = \frac{N_f^2 - 3pq}{4 pq N_f}$, minimized when $pq$ is maximized at $p = (N_f - 1)/2$, yielding $\frac{N_f^2 + 3}{4 N_f(N_f^2 - 1)}$. $\square$

### 4.4 Obstruction 3: Glueball--Meson Mixing and $O(N^{-1/2})$ Near-Degeneracy

Even in the simplest fixed-$J$ two-state system consisting of one bare glueball $G$ and one bare flavor-singlet meson $M$, the inverse propagator matrix with $y \equiv N^{-1/2}$ is
$$
K(s) = \begin{pmatrix}
m_{G,0}^2 - s + y \delta_G + y^2 \delta_{G,2} & y \kappa \\
y \kappa & m_{M,0}^2 - s + y \delta_M + y^2 (\delta_{M,2} - i m_{M,0} \gamma_M)
\end{pmatrix} + O(y^3),
$$
coupled to $T_{\mu\nu}$ via $\mathbf{f} = (y^{-2} f_G,\, y^{-1} f_M)^T$ and to $\pi\pi$ via $\mathbf{g} = (y^2 g_G,\, y g_M)^T$ (suppressing the common kinematic constants $\sqrt{3} m_S$ or $2 m_H$ and keeping $\kappa, f_G, f_M, g_G, g_M, \gamma_M = O(1)$, $\gamma_M \ge 0$, with $N_f$ factors absorbed into the constants for fixed $N_f$). Setting $\Pi(s) = \mathbf{f}^T K(s)^{-1} \mathbf{f}$, $F(s) = \mathbf{f}^T K(s)^{-1} \mathbf{g}$, and $T(s) = \mathbf{g}^T K(s)^{-1} \mathbf{g}$ gives (`C07`):

**Theorem 4.4 (Non-degenerate and $O(N^{-1/2})$ near-degenerate mixing).**
1. **Non-degenerate case** ($m_{G,0}^2 \neq m_{M,0}^2$, setting $\delta_G = \delta_M = 0$): expanding in $y^2 = 1/N$ yields no half-integer powers; the physical (dressed) meson decay constant and glueball--pion coupling are shifted at leading $O(1)$ by mixing,
$$
f_M^{\mathrm{phys}} = f_M - \frac{f_G \kappa}{m_{G,0}^2 - m_{M,0}^2}, \qquad
g_G^{\mathrm{phys}} = g_G + \frac{g_M \kappa}{m_{G,0}^2 - m_{M,0}^2},
$$
so that $F^{(0)}(s) = \frac{f_G g_G^{\mathrm{phys}}}{m_{G,0}^2 - s} + \frac{f_M^{\mathrm{phys}} g_M}{m_{M,0}^2 - s}$ still factorizes with the **exact** shifted residues entering $\Pi^{(1)}(s)$ and $T^{(2)}(s)$:
$$
\Pi^{(1)}(s) = \frac{(f_M^{\mathrm{phys}})^2}{m_{M,0}^2 - s} + \frac{c_{G,1}}{m_{G,0}^2 - s} - \frac{f_G^2\, \Delta m_G^2}{(m_{G,0}^2 - s)^2},
$$
where $\Delta m_G^2 = \delta_{G,2} + \frac{\kappa^2}{m_{G,0}^2 - m_{M,0}^2}$ and $c_{G,1} = \frac{2 f_G f_M \kappa}{m_{G,0}^2 - m_{M,0}^2} - \frac{f_G^2 \kappa^2}{(m_{G,0}^2 - m_{M,0}^2)^2}$. (Note $f_G^{\mathrm{phys}} = f_G$ and $g_M^{\mathrm{phys}} = g_M$ at leading order, so the mixing-induced shift in $f_M^{\mathrm{phys}}$ comes from the $O(N)$ glueball coupling times the $O(N^{-1/2})$ mixing angle.)
2. **Exact or near-degenerate case** ($m_{G,0}^2 = m_{M,0}^2 = \bar{m}^2$, allowing $O(N^{-1/2})$ splitting $\delta_G, \delta_M \in \mathbb{R}$, e.g. from accidental coincidence $\lvert m_{G}^2 - m_{M}^2 \rvert = O(N^{-1/2})$): the two eigenstates mix at $O(1)$ angle with mass-squared splitting $\Delta m_\pm^2 = y \sqrt{(\delta_G - \delta_M)^2 + 4\kappa^2} \gg \Gamma_\pm = O(y^2)$, and individual $F(s)$ residues blow up as $\pm O(N^{1/2})$ with opposite signs, canceling in the asymptotic expansion into **double and triple poles**:
$$
\begin{aligned}
F^{(0)}(s) &= \frac{f_G g_G + f_M g_M}{\bar{m}^2 - s} - \frac{f_G g_M \kappa}{(\bar{m}^2 - s)^2}, \\
\Pi(s) &= N^2 \frac{f_G^2}{\bar{m}^2 - s} - N^{3/2} \frac{f_G^2 \delta_G}{(\bar{m}^2 - s)^2} + N \left[ \frac{f_G^2(\delta_G^2 + \kappa^2)}{(\bar{m}^2 - s)^3} - \frac{2 f_G f_M \kappa + f_G^2 \delta_{G,2}}{(\bar{m}^2 - s)^2} + \frac{f_M^2}{\bar{m}^2 - s} \right] + O(N^{1/2}), \\
T(s) &= N^{-1} \frac{g_M^2}{\bar{m}^2 - s} - N^{-3/2} \frac{g_M^2 \delta_M}{(\bar{m}^2 - s)^2} + N^{-2} \left[ \frac{g_M^2(\delta_M^2 + \kappa^2)}{(\bar{m}^2 - s)^3} - \frac{2 g_G g_M \kappa + g_M^2(\delta_{M,2} - i \bar{m}\gamma_M)}{(\bar{m}^2 - s)^2} + \frac{g_G^2}{\bar{m}^2 - s} \right] + O(N^{-5/2}).
\end{aligned}
$$
Thus a naive simple-pole expansion completely breaks down at an accidental degeneracy: $\Pi^{(1)}$ and $T^{(2)}$ acquire third-order poles (yielding $\delta''(s - \bar{m}^2)$), $F^{(0)}$ acquires a second-order pole ($\delta'(s - \bar{m}^2)$), and $O(N^{3/2})$, $O(N^{-3/2})$ terms appear whenever $\delta_G, \delta_M \neq 0$.

*Proof.* Direct series inversion of $K(s) = K_0(s) + y K_1 + y^2 K_2$ as $K_0^{-1} - y K_0^{-1} K_1 K_0^{-1} + y^2 (K_0^{-1} K_1 K_0^{-1} K_1 K_0^{-1} - K_0^{-1} K_2 K_0^{-1}) + O(y^3)$, followed by partial-fraction decomposition in the non-degenerate case (verified identically via exact power-series Gauss--Jordan inversion in `C07`). $\square$

### 4.5 Obstruction 4: RG-Mixing Asymmetry of $T_{\mu\nu} = T_q(\mu) + T_g(\mu)$

**Proposition 4.5 (Incompleteness of the quark-only operator).** Splitting the traceless spin-2 part $\bar{T}_{\mu\nu} = \bar{T}_q(\mu) + \bar{T}_g(\mu)$ in $\overline{\mathrm{MS}}$ gives the one-loop renormalization-group mixing [7, Eq. (3.9)]
$$
\frac{\partial}{\partial \ln \mu} \begin{pmatrix} A_q^R \\ A_g^R \end{pmatrix} = \frac{\alpha_s(\mu)}{4\pi} \begin{pmatrix} -\tfrac{16}{3} C_F & \tfrac{4}{3} N_f \\ \tfrac{16}{3} C_F & -\tfrac{4}{3} N_f \end{pmatrix} \begin{pmatrix} A_q^R \\ A_g^R \end{pmatrix} + O(\alpha_s^2),
$$
whose entries scale at fixed $N_f$ as $\gamma_{qq}, \gamma_{gq} = O(\alpha_s N) = O(N^0)$ and $\gamma_{qg}, \gamma_{gg} = O(\alpha_s N_f) = O(N_f/N)$ (with conserved sum $A_q^R + A_g^R = A$). Consequently:
1. At every fixed scale $\mu$, $\langle \bar{T}_q(\mu) \bar{T}_q(\mu) \rangle = O(N N_f)$ is **strictly glueball-free and nonnegative at leading order** (glueball poles enter only at $O(N^0 N_f^2)$, matching [3, Eq. (3.33)] for the quark tensor current $j_T$), providing an immediate obstruction-free leading-order bootstrap for the quark GFF $A_q(s; \mu)$ (Section 5.6).
2. However, $\bar{T}_q(\mu)$ **cannot** recover the total $A(s) = A_q(s; \mu) + A_g(s; \mu)$ even on the meson poles alone: because $\gamma_{gq} = O(N^0)$, $\langle 0 \rvert \bar{T}_g(\mu) \lvert M^0 \rangle = O(\sqrt{N N_f})$ is of the **same** leading order as $\langle 0 \rvert \bar{T}_q(\mu) \lvert M^0 \rangle$ (physically, at the one-loop fixed point of [7, Eq. (3.9)], running $\mu \to \infty$ transfers a fraction $1 - \frac{N_f}{4 C_F + N_f} \to 1$ of every meson's momentum into gluons at fixed $N_f$ — reducing to $1 - \frac{3 N_f}{16 + 3 N_f}$ at $N = 3$, $C_F = 4/3$ — so $A_q^R(0; \mu)$ flows to $O(N_f/N)$ as $\mu \to \infty$ while $A_g^R(0; \mu) \to 1$).
3. In the scalar ($J = 0$) channel at $m_q = 0$, the renormalized quark trace is purely anomalous [7, Eq. (4.35)]: $\eta_{\mu\nu} T_{qR}^{\mu\nu} = \frac{\alpha_s N_f}{12\pi}(F^2)_R = O(N_f/N) T^\mu{}_\mu$, leaving no leading-order $O(N N_f)$ quark-bilinear scalar probe of $T^\mu{}_\mu$.

---

## 5. The Two-Sector Pinched-Weight Large-$N$ Dispersive Bootstrap

We now formulate the two-sector dispersive bootstrap that addresses Obstructions 1--4 while treating glueball and meson poles consistently (leaving a joint coupled numerical optimization with explicit mixing to future work; see Section 6.5).

### 5.1 Two-Sector Congruence Hierarchy ($2 \times 2$, $3 \times 3$, and $4 \times 4$)

Rather than imposing a single $N$-rescaling on $\mathcal{B}_J(s)$ at all energies, we separate the spectrum into the **meson** and **glueball** sectors using two distinct congruence scalings that match the exact vector of couplings in each channel (`C06`):
- **For $2 \times 2$ $(T, \pi\pi)$:** $D_M^{(2)} = \operatorname{diag}(N^{-1/2},\, N^{1/2})$ and $D_G^{(2)} = \operatorname{diag}(N^{-1},\, N)$.
- **For $3 \times 3$ $(T, \pi\pi, G_0 G_0)$** (active for $s > 4 m_{G_0}^2$, where the couplings scale as $(N^1, N^{-1}, N^{-1})$ on glueballs and $(N^{1/2}, N^{-1/2}, N^{-3/2})$ on mesons):
$$
D_M^{(3)} = \operatorname{diag}(N^{-1/2},\, N^{1/2},\, N^{3/2}), \qquad
D_G^{(3)} = \operatorname{diag}(N^{-1},\, N,\, N).
$$
- **For $4 \times 4$ $(T, \bar{T}_q(\mu), \pi\pi, G_0 G_0)$** ($J = 2$, $s > 4 m_{G_0}^2$, where $\bar{T}_q(\mu)$ couples as $N^0$ to glueballs and $N^{1/2}$ to mesons; drop the last row/column for $s \le 4 m_{G_0}^2$):
$$
D_M^{(4)} = \operatorname{diag}(N^{-1/2},\, N^{-1/2},\, N^{1/2},\, N^{3/2}), \qquad
D_G^{(4)} = \operatorname{diag}(N^{-1},\, 1,\, N,\, N).
$$
On a meson pole $M^0$, every entry of $D_M \mathcal{B}_J D_M$ is $O(N^0)$; on a glueball pole $G$, every entry of $D_G \mathcal{B}_J D_G$ is $O(N^0)$. (Explicitly normalizing out $N_f$ replaces $N^{-1/2} \to (N N_f)^{-1/2}$ on $T, \bar{T}_q$ and $N^{1/2} \to (N N_f)^{1/2}$ on $\pi\pi$ in $D_M$, yielding the exact $N_f$-independent constants $1/12, 1/24$ of Proposition 3.2.)

### 5.2 Exact Pinched-Weight (Double-Zero) Congruence

To suppress the $O(N^2)$ glueball poles (and their $O(N)$ $\delta, \delta'$ shifts) inside $D_M \mathcal{B}_J D_M$, and simultaneously suppress the $O(N^{-1})$ meson poles (and their $O(N^{-2})$ $\delta, \delta', \mathrm{Pf}$ shifts) inside $D_G \mathcal{B}_J D_G$, fix an arbitrary UV cutoff $\Lambda > 0$ (avoiding all resonance masses) and let $\{m_{G,a}^2\}_{a=1}^{K_G}$ and $\{m_{M,b}^2\}_{b=1}^{K_M}$ be the distinct leading-order ($N \to \infty$) spin-$J$ glueball and meson pole masses squared strictly below $\Lambda^2$. Define the real polynomial annihilators
$$
W_G(s) = \prod_{a=1}^{K_G} \left(1 - \frac{s}{m_{G,a}^2}\right), \qquad
W_M(s) = \prod_{b=1}^{K_M} \left(1 - \frac{s}{m_{M,b}^2}\right)
$$
(with the empty product equal to $1$ if $K_G = 0$ or $K_M = 0$), and apply the **exact finite-$N$ real congruences** to the $2 \times 2$ block $\mathcal{B}_J^{(2)}(s) \succeq 0$ (using $T^{(\mathbf{1})}$ or $\mathcal{T}_{aaaa}$ for the $\pi\pi$ channel):
$$
\widetilde{\mathcal{B}}_{J,M}(s) \equiv \begin{pmatrix} N^{-1/2} W_G(s) & 0 \\ 0 & N^{1/2} \end{pmatrix} \mathcal{B}_J^{(2)}(s) \begin{pmatrix} N^{-1/2} W_G(s) & 0 \\ 0 & N^{1/2} \end{pmatrix}
= \begin{pmatrix} N^{-1} W_G(s)^2 \rho_J^{(TT)}(s) & W_G(s) \operatorname{Im}\hat{F}_{J,\pi}(s) \\ W_G(s) \operatorname{Im}\hat{F}_{J,\pi}(s) & \tfrac{1}{2} N \operatorname{Im} a_J^{\pi\pi}(s) \end{pmatrix} \succeq 0,
$$
$$
\widetilde{\mathcal{B}}_{J,G}(s) \equiv \begin{pmatrix} N^{-1} & 0 \\ 0 & N W_M(s) \end{pmatrix} \mathcal{B}_J^{(2)}(s) \begin{pmatrix} N^{-1} & 0 \\ 0 & N W_M(s) \end{pmatrix}
= \begin{pmatrix} N^{-2} \rho_J^{(TT)}(s) & W_M(s) \operatorname{Im}\hat{F}_{J,\pi}(s) \\ W_M(s) \operatorname{Im}\hat{F}_{J,\pi}(s) & \tfrac{1}{2} N^2 W_M(s)^2 \operatorname{Im} a_J^{\pi\pi}(s) \end{pmatrix} \succeq 0.
$$

**Theorem 5.1 (Double-zero elimination and arbitrary $(p, q)$ degenerate-multiplet positivity).** Let $\varphi(s) \ge 0$ be any smooth test function supported in $(0, \Lambda^2)$.
1. **Elimination of all LO poles and NLO $\delta, \delta', \mathrm{Pf}$ contaminations:** Because $\widetilde{\mathcal{B}}_{J,M}(s) \succeq 0$ and $\widetilde{\mathcal{B}}_{J,G}(s) \succeq 0$ hold **before** taking $N \to \infty$, and $W_G(s)^2$ (resp. $W_M(s)^2$) vanishes to **second order** at every $m_{G,a}^2$ (resp. $m_{M,b}^2$):
   - In $\widetilde{\mathcal{B}}_{J,M}$, $W_G(s)^2$ annihilates the $O(N^2)$ glueball poles $\delta(s - m_{G,a}^2)$, the $O(N^{3/2})$ double poles $\delta'(s - m_{G,a}^2)$, and **both** the $O(N)$ $\delta(s - m_{G,a}^2)$ and $\delta'(s - m_{G,a}^2)$ NLO glueball shifts; $W_G(s)$ annihilates the $O(N^0)$ glueball pole $\delta(s - m_{G,a}^2)$ in $\operatorname{Im}\hat{F}_{J,\pi}$.
   - In $\widetilde{\mathcal{B}}_{J,G}$, $W_M(s)^2$ annihilates the $O(N^{-1})$ meson poles $\delta(s - m_{M,b}^2)$, the $O(N^{-3/2})$ double poles, **and** the $O(N^{-2})$ $\delta(s - m_{M,b}^2)$, $\delta'(s - m_{M,b}^2)$, and Hadamard finite-part singularities: $(s - m_{M,b}^2)^2\, \mathrm{Pf}(s - m_{M,b}^2)^{-2} = 1 > 0$, leaving a smooth, strictly nonnegative contribution (corresponding to the regular finite-width wings) alongside the nonnegative two-meson continuum and the glueball poles $\delta(s - m_{G,a}^2)$ weighted by $W_M(m_{G,a}^2)^2 > 0$.
2. **Automatic handling of arbitrary $(p, q)$ exact or $O(N^{-1/2})$ near-degenerate multiplets:** Suppose $p$ bare glueballs and $q$ bare flavor-singlet mesons coincide at $m_{G,a}^2 = m_{M,b}^2 = \bar{m}^2$, with inverse propagator $K(s) = (\bar{m}^2 - s)\mathbf{1}_{p+q} + y K_1 + y^2 K_2$, where $K_1 = \begin{pmatrix} D_G & B \\ B^T & D_M \end{pmatrix}$ is real symmetric ($D_G \in \mathbb{R}^{p\times p}$, $B \in \mathbb{R}^{p\times q}$, $D_M \in \mathbb{R}^{q\times q}$), $T$-couplings $(y^{-2} \mathbf{f}_G, y^{-1} \mathbf{f}_M)$, and $\pi\pi$-couplings $(y^2 \mathbf{g}_G, y \mathbf{g}_M)$. Write $W_G(s) = (\bar{m}^2 - s)\widehat{W}_G(s)$ with $\widehat{W}_G(\bar{m}^2) \neq 0$. Expanding $K(s)^{-1}$ to $O(y^2)$ and multiplying by $W_G(s)^2$ turns the triple pole of $\Pi^{(1)}$ into a **simple** pole at $s = \bar{m}^2$ with strictly nonnegative residue, turns the double pole of $F^{(0)}$ into a simple pole, and produces a finite $O(1)$ PSD residue matrix at $s = \bar{m}^2$ (`C07`):
$$
\operatorname{Res}_{s=\bar{m}^2} \begin{pmatrix} W_G^2 \Pi^{(1)} & W_G F^{(0)} \\ W_G F^{(0)} & T^{(1)} \end{pmatrix}
= \begin{pmatrix} \widehat{W}_G(\bar{m}^2)^2\, \mathbf{f}_G^T (D_G^2 + B B^T) \mathbf{f}_G & -\widehat{W}_G(\bar{m}^2)\, \mathbf{f}_G^T B \mathbf{g}_M \\ -\widehat{W}_G(\bar{m}^2)\, \mathbf{f}_G^T B \mathbf{g}_M & \mathbf{g}_M^T \mathbf{g}_M \end{pmatrix} \succeq 0,
$$
and symmetrically for $\widetilde{\mathcal{B}}_{J,G}$ (replacing $D_G, B, \mathbf{f}_G, \mathbf{g}_M$ by $D_M, B^T, \mathbf{g}_M, \mathbf{f}_G$, with the $(2,2)$ meson width term in $K_2$ contributing only a double pole $(\bar{m}^2 - s)^{-2}$, whose singular residue at $s = \bar{m}^2$ is eliminated by $W_M(s)^2$, leaving only a smooth nonnegative constant in the absorptive part).

*Proof.* For any finite $N$, $\widetilde{\mathcal{B}}_{J,M}(s) \succeq 0$ and $\widetilde{\mathcal{B}}_{J,G}(s) \succeq 0$ are real congruences of $\mathcal{B}_J^{(2)}(s) \succeq 0$. Part (1) follows from $x^2 \delta(x) = x^2 \delta'(x) = 0$ and $\langle x^2 \mathrm{Pf}(x^{-2}), \varphi \rangle = \langle \mathrm{Pf}(x^{-2}), x^2 \varphi \rangle = \int \varphi(x)\, dx$ (since $x^2 \varphi$ vanishes with its first derivative at $x = 0$, the Hadamard subtraction drops out). For Part (2), in $K_0^{-1} K_1 K_0^{-1} K_1 K_0^{-1} = (\bar{m}^2 - s)^{-3} K_1^2$, the $(G, G)$ block of $K_1^2$ is $D_G^2 + B B^T$, while the $(G, M)$ block of $-K_0^{-1} K_1 K_0^{-1}$ is $-(\bar{m}^2 - s)^{-2} B$, and the $(M, M)$ block of $K_0^{-1}$ is $(\bar{m}^2 - s)^{-1}\mathbf{1}_q$. Multiplying by $W_G^2$ and $W_G$ respectively leaves the displayed $2 \times 2$ matrix, which is the sum of two manifestly PSD matrices: $\operatorname{diag}(\widehat{W}_G^2 \|D_G \mathbf{f}_G\|^2, 0)$ (since $D_G = D_G^T$) plus the $2 \times 2$ Gram matrix $U U^T$ of $U = \begin{pmatrix} \widehat{W}_G \mathbf{f}_G^T B \\ -\mathbf{g}_M^T \end{pmatrix} \in \mathbb{R}^{2 \times q}$ (equivalently, Cauchy--Schwarz gives $\|B^T \mathbf{f}_G\|^2 \|\mathbf{g}_M\|^2 \ge (\mathbf{f}_G^T B \mathbf{g}_M)^2$). For $(p, q) = (1, 1)$ this reduces to $f_G^2(\delta_G^2 + \kappa^2) g_M^2 - (f_G g_M \kappa)^2 = (f_G g_M \delta_G)^2 \ge 0$; for $(p, q) = (2, 1)$ it is verified directly by exact series inversion in `C07`. $\square$

*Note on $F^{(0)}$ simple-pole ambiguity at degeneracy:* In Theorem 5.1(2), multiplying $F^{(0)}$ by $W_G(s)$ isolates the mixing double-pole coefficient $-f_G g_M \kappa$ while projecting out the simple-pole part $f_G g_G + f_M g_M$. If a degeneracy $\bar{m}$ actually occurs, $W_G(s)$ bounds the double-pole piece cleanly; bounding $f_G g_G + f_M g_M$ separately requires the individual finite-$N$ (split) doublet poles at $s_\pm = \bar{m}^2 \pm O(N^{-1/2})$ (which do not collide since $\Delta m_\pm^2 \gg \Gamma_\pm$) using the linear-in-spectral-density $\mathcal{B}_J^{(2)}(s)$ directly in a $2 \times 2$ window around $\bar{m}^2$ without multiplying by $W_G$.

### 5.3 Finite-Cutoff FESR Formulation and OPE-Amplification Caveat

Evaluating the Cauchy contour integral around the circle $\lvert s\rvert = \Lambda^2$ (with $\Lambda^2$ avoiding poles and taking $\Pi_J^{(1)}(s)$ and $\mathcal{T}_{aaaa}^{(2)}(s, t, u)$ from their OPE / pQCD expansions on the circle) gives the **pinched finite-energy sum rules** (FESRs): for any integer $m \ge 0$ (and $m \le -1$ when $F_J, \Pi_J$ are regular at $s = 0$, or with an inner IR circle $\lvert s\rvert = \mu_{\mathrm{IR}}^2$ for $\mathcal{T}_{aaaa}^{(2)}$),
$$
\int_{\mu_{\mathrm{IR}}^2}^{\Lambda^2} ds\, s^m\, W_G(s)^2\, \rho_{J}^{(1)}(s) = -\frac{1}{2\pi i} \oint_{\lvert s\rvert = \Lambda^2} ds\, s^m\, W_G(s)^2\, \Pi_J^{(1),\mathrm{OPE}}(s) + (\text{IR residue at } s = 0 \text{ if } m \le -1),
$$
where the left-hand side contains **strictly nonnegative** contributions on the meson poles (and degenerate doublets) plus zero contribution from all non-degenerate glueball poles below $\Lambda^2$. Note an additional benefit of $\Pi_J^{(1)}$: for $W_G(s)^2 \rho_J^{(1)}(s)$ integrated up to $\Lambda^2$, **no** subtraction is needed at $s = 0$ (because the integral terminates at $\Lambda^2$), giving direct access to $m = -1$ ($p = 0$) and $m = 0$ ($p = -1$) moments. (Specifically, $m = -1$ ($p = 0$) involves the $s = 0$ value $\Pi_J^{(1)}(0)$ through the $s = 0$ residue, whereas taking $m \ge 0$ eliminates both the $s = 0$ residue and the $C^2/R^2$ counterterm identically because $\oint_{\lvert s\rvert = \Lambda^2} s^m W_G(s)^2 \cdot \text{const}\, ds = 0$ for all $m \ge 0$.)

**Important caveat (OPE amplification and duality violations for large $K_G$).** Expanding $W_G(s)^2 = \sum_{r=0}^{2 K_G} w_r s^r$, the circle integral couples to the OPE condensate of dimension $d_r = 2(r + m + 1) + 4$ (up to $d = 4 K_G + 2m + 6$), and the weighted $\ell_1$ norm $\sum_r \lvert w_r\rvert \Lambda^{2r}$ grows rapidly with $K_G$. Check `C08` verifies on a unit-spaced pole comb with $\Lambda^2 = 9/2$ that while the FESR identity holds identically for every $K_G \in \{0, 1, 2, 3\}$, the $\ell_1$ circle-moment norm jumps from $1$ ($K_G = 0$) to **$1996.97$** ($K_G = 3$). Therefore:
- The pinched FESR is least affected by condensate amplification in the **low-energy window $m_{M_1} < \Lambda < m_{G_1}$** where $K_G = 0$ ($W_G \equiv 1$): in real QCD, the lightest $0^{++}$ and $2^{++}$ glueballs sit around $1.6$--$2.4\text{ GeV}$ while $\rho(775), f_0(980), f_2(1275)$ lie below, and even $K_G = 1$ (eliminating the single lowest $0^{++}$ glueball $G_0$) adds only a single factor $(1 - s/m_{G_0}^2)^2$ (also pinching at $s = m_{G_0}^2$ suppresses the $G_0$ duality-violation peak, though it doubles the highest condensate dimension by $+4$).
- To push $\Lambda$ past the first few glueballs without amplifying condensates, one uses **infinite-cutoff ($\Lambda = \infty$) subtracted dispersion relations** (Section 5.4) or switches to the **quark-only $T_q(\mu)$ probe** for the quark part $A_q(s; \mu)$ (Section 5.6).

### 5.4 Global ($\Lambda = \infty$) Sector-Resolved Formulation

Under assumption (A5) (discrete, non-accumulating, mutually non-degenerate glueball and meson spectra $\mathcal{S}_G^{(J)} = \{m_{G,a}^2\}$ and $\mathcal{S}_M^{(J)} = \{m_{M,b}^2\}$, $\mathcal{S}_G^{(J)} \cap \mathcal{S}_M^{(J)} = \emptyset$, with any finite set of $O(N^{-1/2})$ near-degeneracies excised and treated by Theorem 5.1(2), and absolute convergence of the subtracted spectral sums), the leading $O(N^0)$ pion form factor spectral density splits unambiguously into
$$
\rho_J^{(T\pi\pi)}(s) = \rho_{J,M}^{(T\pi\pi)}(s) + \rho_{J,G}^{(T\pi\pi)}(s), \qquad
b_{J,k} = b_{J,k}^{(M)} + b_{J,k}^{(G)},
$$
where $\rho_{J,M}^{(T\pi\pi)}$ is supported on $\mathcal{S}_M^{(J)}$ and $\rho_{J,G}^{(T\pi\pi)}$ is supported on $\mathcal{S}_G^{(J)}$. Applying Theorem 5.1(1) in a tiny neighborhood of each individual pole (with $W_G$ avoiding only the single pole if near-degenerate) yields the globally positive, meromorphic **meson-sector** density $\rho_{J,M}^{(1)}(s) \equiv \frac{1}{N N_f} \sum_{b} (f_{M,b}^{\mathrm{phys}})^2 \delta(s - m_{M,b}^2) \ge 0$ (whose subtracted moments are $a_{J,p}^{(1),M} = \int_{M^2}^\infty \frac{dx}{x^{p+1}} \rho_{J,M}^{(1)}(x) > 0$) and **glueball-sector** density $\rho_J^{(0)}(s) = \frac{1}{N^2}\sum_a f_{G,a}^2 \delta(s - m_{G,a}^2) \ge 0$ (whose subtracted moments are $a_{J,p}^{(0)} = \int_{M_G^2}^\infty \frac{dx}{x^{p+1}} \rho_J^{(0)}(x) > 0$, directly matching the full pure-glue two-point function). They satisfy the coupled linear PSD conditions at every pole (`C04`):
$$
\begin{pmatrix} \rho_{J,M}^{(1)}(s) & \sqrt{c_{J,M}}\, \rho_{J,M}^{(T\pi\pi)}(s) \\ \sqrt{c_{J,M}}\, \rho_{J,M}^{(T\pi\pi)}(s) & \pi^{-1} n_J \rho_J^{(4\pi),(1)}(s) \end{pmatrix} \succeq 0, \qquad
\begin{pmatrix} \rho_J^{(0)}(s) & \sqrt{c_{J,G}}\, \rho_{J,G}^{(T\pi\pi)}(s) \\ \sqrt{c_{J,G}}\, \rho_{J,G}^{(T\pi\pi)}(s) & \pi^{-1} n_J \rho_{J,G}^{(D),(2)}(s) \end{pmatrix} \succeq 0,
$$
with $(c_{0,M}, c_{2,M}) = (\frac{1}{12}, \frac{1}{24})$ and $(c_{0,G}, c_{2,G}) = (\frac{1}{3}, \frac{1}{6})$, coupled to:
1. the global Ward identities $\sum_{b} r_{J,M,b} / m_{J,M,b}^2 + \sum_a r_{J,G,a} / m_{J,G,a}^2 = 1$ (and superconvergence $\sum r_{J,M,b} + \sum r_{J,G,a} = 0$) for $J \in \{0, 2\}$;
2. the planar $\pi\pi$ crossing/null constraints $\langle X_{n,\ell} \rangle = \langle Y_{n,k} \rangle = 0$ on $\rho_J^{(4\pi),(1)}$;
3. the NLO $\pi\pi$ and $G_0 G_0$ dispersion relations and null constraints (Sections 5.5--5.6; massive $G_0 G_0$ null-constraint bounds are not certified here).

*Note on accessing $a_{J,p}^{(1),M}$ and $\rho_{J,G}^{(D),(2)}$ from full correlators:* In the global formulation, $a_{J,p}^{(1),M}$ differs from the full $O(N N_f)$ derivative $a_{J,p}^{(1)} = \frac{1}{p!}\partial_s^p \Pi_J^{(1)}(0)$ by the subtracted NLO glueball pole shifts $\sum_a \big(\frac{c_{G,a,1}}{m_{G,a}^{2p+2}} - \frac{(p+1) f_{G,a}^2 \Delta m_{G,a}^2}{m_{G,a}^{2p+4}}\big)$ (similarly, $\rho_{J,G}^{(D),(2)}$ sits inside the full $O(N^{-2})$ absorptive part $\operatorname{Im}\mathcal{T}_{aaaa}^{(2)}$ alongside the nonnegative two-meson cut and the NLO meson pole shifts/Hadamard parts). Whenever those glueball-shift (resp. meson-shift) parameters are unknown, the **pinched-weight** dispersion relation of Section 5.2--5.3 removes them **without knowing their values** (requiring only the LO glueball or meson masses below $\Lambda$). Furthermore, on $\mathcal{S}_M^{(J)} \cap \mathcal{S}_G^{(J)} = \emptyset$, multiplying by $W_M(s)^2$ on a finite interval $[\mu_{\mathrm{IR}}^2, \Lambda^2]$ (and then dividing each isolated glueball-pole bound by $W_M(m_{G,a}^2)^2 > 0$) avoids needing any prior subtraction of the two-meson cut because the two-meson cut in $\operatorname{Im}\mathcal{T}_{aaaa}^{(2)}$ is **nonnegative** (so keeping it on the right-hand side only yields a valid, looser upper bound on $\rho_{J,G}^{(D),(2)}$).

### 5.5 Infrared-Arc Dispersion Relation for NLO $\pi\pi \to \pi\pi$ ($O(N^{-2})$)

Fix an optimal elastic generator $T^a = T^{\mathrm{opt}}$ (Proposition 4.3(2)) and consider the fully $s \leftrightarrow t \leftrightarrow u$ symmetric elastic amplitude $\mathcal{T}_{aaaa}(s, t, u) = N^{-1} \mathcal{T}_{aaaa}^{(1)}(s, t, u) + N^{-2} \mathcal{T}_{aaaa}^{(2)}(s, t, u) + O(N^{-3})$. Fix $t$ in a small real neighborhood of $0$ with $t \le 0$ and pick an infrared cutoff $\mu_{\mathrm{IR}}$ obeying the hierarchy
$$
4 m_{\eta'}^2 = O(N_f/N) \;\ll\; \mu_{\mathrm{IR}}^2 \;\ll\; \min(M^2, M_G^2).
$$
Introducing the crossing-symmetric variable $z = s + t/2$ (so $s = z - t/2$, $u = -z - t/2$, and $\mathcal{T}_{aaaa}^{(2)}$ is **even** in $z$), because $\lvert \mathcal{T}_{aaaa}^{(2)}(s, t, -s-t) \rvert = o(\lvert s\rvert^2)$ (assumption (A3)), integrating $\frac{\mathcal{T}_{aaaa}^{(2)}(z' - t/2, t, -z' - t/2)}{z'^{2m+1}}$ ($m \ge 1$, i.e. $q = 2m \ge 2$ even) around the keyhole contour with inner circle $\lvert z'\rvert = \mu_{\mathrm{IR}}^2$ and outer circle at $\infty$ gives
$$
\tilde{g}_{2m}^{(G)}(\mu_{\mathrm{IR}}; t) \equiv \frac{1}{2} \cdot \frac{1}{2\pi i} \oint_{\lvert z'\rvert = \mu_{\mathrm{IR}}^2} \frac{dz'}{z'^{2m+1}}\, \mathcal{T}_{aaaa}^{(2)}(z' - t/2, t, -z' - t/2)
= \frac{1}{\pi} \int_{\mu_{\mathrm{IR}}^2 - t/2}^{\infty} \frac{dx}{(x + t/2)^{2m+1}}\, \operatorname{Im}_s \mathcal{T}_{aaaa}^{(2)}(x, t, -x - t)
$$
(at $t = 0$, the integral starts at $x = \mu_{\mathrm{IR}}^2$; for small $t < 0$, the branch point sits at $z' = t/2$, strictly inside $\lvert z'\rvert = \mu_{\mathrm{IR}}^2$ provided $\lvert t\rvert < 2 \mu_{\mathrm{IR}}^2$, and the right cut exits the circle at $x = \mu_{\mathrm{IR}}^2 - t/2$). The left-hand side is computable in principle from one-loop $SU(N_f)$ $\chi$PT (including the exact one-loop $\ln(-s/\mu_{\mathrm{IR}}^2)$ and the $O(p^4)$ $1/N^2$ low-energy constants, with the $\eta'\eta'$ threshold correction suppressed by $O(m_{\eta'}^4 / \mu_{\mathrm{IR}}^4) = O(N_f^2 / (N^2 \mu_{\mathrm{IR}}^4))$). In particular, at $t = 0$ and $m = 1$ ($q = 2$), for an idealized pure-glueball amplitude with no massless cut or NLO meson-pole shifts, $\tilde{g}_{2m}^{(G)}(0; 0) = g_{2m,0}^{(G)} = \frac{1}{2}[s^{2m}]\mathcal{T}_{aaaa}^{(2)}(s, 0, -s) = \langle x^{-2m} \rangle_G$.

When applying a pinched weight on a finite outer circle $\lvert z'\rvert = \Lambda^2$ (to eliminate all $O(N^{-2})$ meson $\delta, \delta', \mathrm{Pf}$ contaminations below $\Lambda^2$), one replaces $W_M(s)$ by the even-in-$z'$ product $\widetilde{W}_M(z') \equiv W_M(z' - t/2) W_M(-z' - t/2) = \prod_{b=1}^{K_M} [(1 - s/m_{M,b}^2)(1 - u/m_{M,b}^2)]$, which is real on both cuts and satisfies $\widetilde{W}_M(z')^2 = 0$ to **second order** at **both** $s = m_{M,b}^2$ **and** $u = m_{M,b}^2$, giving the exact $s \leftrightarrow u$-symmetric pinched arc sum rule (for $m \ge 1$)
$$
\frac{1}{\pi} \int_{\mu_{\mathrm{IR}}^2}^{\Lambda^2} \frac{dx}{x^{2m+1}}\, \widetilde{W}_M(x)^2\, \operatorname{Im}_s \mathcal{T}_{aaaa}^{(2)}(x, 0, -x)
= \frac{1}{4\pi i}\!\left(\oint_{\lvert s\rvert = \mu_{\mathrm{IR}}^2} - \oint_{\lvert s\rvert = \Lambda^2}\right) \frac{ds}{s^{2m+1}}\, \widetilde{W}_M(s)^2\, \mathcal{T}_{aaaa}^{(2)}(s, 0, -s),
$$
where at $t = 0$, $\widetilde{W}_M(s) = \prod_{b=1}^{K_M} (1 - s^2 / m_{M,b}^4)$, and **every** term in the integrand on the left-hand side is strictly nonnegative (glueball poles, smooth nonnegative two-meson continuum, and regular nonnegative meson-width wings).

### 5.6 Auxiliary Channels: $(T, \pi\pi, G_0 G_0)$ Tightening, $\pi G_0 \to \pi G_0$, and $\bar{T}_q(\mu)$

1. **$3 \times 3$ $(T, \pi\pi, G_0 G_0)$ Schur-complement tightening:** For every energy $s > 4 m_{G_0}^2$, the $3 \times 3$ matrix $D_G^{(3)} \mathcal{B}_J^{(3)}(s) D_G^{(3)} \succeq 0$ (Theorem 3.1, Proposition 3.2) implies the exact Schur-complement constraint (whenever $\operatorname{Im} a_J^{GG,(2)} > 0$)
$$
\left(\rho_J^{(0)} - \frac{\alpha_{J,G}(s)(\operatorname{Im} F_J^{(G)})^2}{\tfrac{1}{2}\operatorname{Im} a_J^{GG,(2)}}\right)
\left(\tfrac{1}{2}\operatorname{Im} a_J^{\pi\pi,(2)} - \frac{(\tfrac{1}{2}\operatorname{Im} a_J^{\pi G,(2)})^2}{\tfrac{1}{2}\operatorname{Im} a_J^{GG,(2)}}\right)
\ge \left(\sqrt{\alpha_{J,\pi}}\operatorname{Im} F_J - \frac{\sqrt{\alpha_{J,G}(s)}\operatorname{Im} F_J^{(G)} \cdot \tfrac{1}{2}\operatorname{Im} a_J^{\pi G,(2)}}{\tfrac{1}{2}\operatorname{Im} a_J^{GG,(2)}}\right)^2,
$$
requiring **no** $2$-meson cut subtraction in $G_0 G_0 \to G_0 G_0$ or $F_J^{(G)}$ (both are strictly meromorphic at leading $O(N^{-2})$ and $O(N^0)$ respectively). Note that because the lightest $0^{++}$ glueball $G_0$ lies at $s = m_{G_0}^2 < 4 m_{G_0}^2$ (and in pure-glue QCD the lightest $2^{++}$ glueball also satisfies $m_{G_2} < 2 m_{G_0}$; cf. [2, Sec. 5, Eq. (5.1)]), $G_0$ and $G_2$ sit **below** the $G_0 G_0$ threshold and enter $3 \times 3$ positivity only via the $2 \times 2$ $(T, \pi\pi)$ block, while excited glueballs with $m_{G,a} > 2 m_{G_0}$ satisfy the full $3 \times 3$ bound. Because the external $G_0$ legs are massive ($s + t + u = 4 m_{G_0}^2$, $\cos\theta_s = 1 + \frac{2t}{s - 4 m_{G_0}^2}$), $G_0 G_0 \to G_0 G_0$ obeys twice-subtracted **massive** STU null constraints — **not** the massless ($s + t + u = 0$) null constraints $N_{4,1}, N_{5,1}, \dots$ of Section 6.4 — and must include isolated $0^{++}$ and $2^{++}$ sub-threshold poles (cf. [2, Secs. 5.1--5.2, App. F], cited for context only; massive $G_0 G_0$ null-constraint bounds are not certified in this work).

2. **Elastic $\pi^a G_0 \to \pi^b G_0$ fixed-$t$ sum rule:** Write $\mathcal{T}_{\pi^a G_0 \to \pi^b G_0}(s, t, u) = \delta^{ab} \mathcal{M}_{\pi G}(s, t, u)$ with $s + t + u = 2 m_{G_0}^2$, $s = -(p_\pi + p_G)^2$, $t = -(p_\pi - p_\pi')^2$, $u = -(p_\pi - p_G')^2$. At leading order $O(N^{-2})$, $\mathcal{M}_{\pi G}$ is **strictly meromorphic** (both the $t$-channel two-pion loop at $O(N^{-3})$ and two-glueball loop at $O(N^{-4})$ are subleading). Its $s$-channel poles are the massless pion ($s = 0$, residue $g_{G_0\pi\pi}^2 m_{G_0}^2$) and massive adjoint mesons ($s = m_n^2 > 0$, spin $J$); its $t$-channel poles are flavor-singlet glueballs and mesons ($t = m_{t,r}^2 > 0$, including $G_0$ and $G_2$). Put $\mathcal{M}_{\pi G}^{(2)} = N^2 \mathcal{M}_{\pi G}$, $\hat{g}_{G_0\pi\pi} = N g_{G_0\pi\pi}$, and $z = s + t/2 - m_{G_0}^2$ (so $s = m_{G_0}^2 - t/2 + z$, $u = m_{G_0}^2 - t/2 - z$, and $\mathcal{M}_{\pi G}^{(2)}$ is even in $z$). At any $s = m_n^2 > m_{G_0}^2$ (or $s < m_{G_0}^2$, $s \neq 0$), the $s$-channel scattering cosine is $\cos\theta_s = 1 + \frac{2 s t}{(s - m_{G_0}^2)^2}$, which satisfies $\cos\theta_s > 1$ (hence $P_J(\cos\theta_s) \ge 1 > 0$) for **all** $t > 0$.

**Proposition 5.2 (Meromorphic $\pi G_0 \to \pi G_0$ fixed-$t$ sum rule).** Fix $t > 0$ avoiding all $t$-channel pole masses squared $\{m_{t,r}^2\}$ as well as the isolated $s$-channel sign-change points $\{2(m_{G_0}^2 - m_n^2)\}$ (so $m_n^2 + t/2 - m_{G_0}^2 \neq 0$ for every $s$-channel meson $n$), let $\alpha_0(t) \equiv \max(\alpha_{\mathbb{P}}(t), \alpha_f(t))$ denote the leading flavor-singlet $t$-channel Regge intercept, and assume $\lvert \mathcal{M}_{\pi G}^{(2)}(s, t, 2 m_{G_0}^2 - s - t) \rvert = o(\lvert s\rvert^{2k})$ for an integer $k \ge 1$ with $2k > \alpha_0(t)$, together with the property that every $s$-channel pole has a **finite-spin** polynomial residue in $t$ (no infinite degenerate spin tower causing simultaneous $(s, t)$ poles). Expanding $\mathcal{M}_{\pi G}^{(2)} = \sum_{k=0}^\infty a_{2k}^{\pi G}(t) z^{2k}$ near $z = 0$:
- **For $t > 2 m_{G_0}^2$** (so $t/2 - m_{G_0}^2 > 0$ and $m_n^2 + t/2 - m_{G_0}^2 > 0$ for all $m_n^2 > 0$): every $s$-channel and $u$-channel pole gives a strictly positive contribution (and because any fixed-$t$ $t$-channel pole of spin $J_t \le \alpha_0(t) < 2k$ is a polynomial of degree $J_t$ in $z$, it vanishes identically from the $z^{2k}$ coefficient):
$$
a_{2k}^{\pi G}(t) = \frac{2 \hat{g}_{G_0\pi\pi}^2 m_{G_0}^2}{(t/2 - m_{G_0}^2)^{2k+1}} + \sum_{n, J} \frac{2 c_{n,J}^{\pi G}\, P_J\!\big(1 + \tfrac{2 m_n^2 t}{(m_n^2 - m_{G_0}^2)^2}\big)}{(m_n^2 + t/2 - m_{G_0}^2)^{2k+1}} \;\ge\; \frac{2 \hat{g}_{G_0\pi\pi}^2 m_{G_0}^2}{(t/2 - m_{G_0}^2)^{2k+1}},
$$
which directly yields a cut-free upper bound on the lightest glueball--pion coupling $\hat{g}_{G_0\pi\pi}^2$ (at the cost of requiring a higher subtraction index $2k > \alpha_0(t)$).
- **For $0 < t < 2 m_{G_0}^2$** ($t \neq 2(m_{G_0}^2 - m_n^2)$; where $\alpha_0(t)$ is smaller, allowing $k = 1$ for sufficiently small $t$ since $\alpha_0(0) = \alpha_{\mathbb{P}}(0) < 2$): the pion pole denominator $t/2 - m_{G_0}^2 < 0$ is **negative**, and likewise any light $s$-channel adjoint meson satisfying $0 < m_n^2 < m_{G_0}^2 - t/2$ (such as $\rho(775)$ in physical QCD when $t$ is small) has negative denominator $m_n^2 + t/2 - m_{G_0}^2 = -(m_{G_0}^2 - t/2 - m_n^2) < 0$. Moving the pion pole and this finite set of light mesons to the left-hand side gives a strictly positive sum rule over the remaining heavy mesons $m_n^2 > m_{G_0}^2 - t/2$:
$$
a_{2k}^{\pi G}(t) + \frac{2 \hat{g}_{G_0\pi\pi}^2 m_{G_0}^2}{(m_{G_0}^2 - t/2)^{2k+1}} + \sum_{\substack{n, J \\ 0 < m_n^2 < m_{G_0}^2 - t/2}} \frac{2 c_{n,J}^{\pi G}\, P_J(\cos\theta_s)}{(m_{G_0}^2 - t/2 - m_n^2)^{2k+1}}
= \sum_{\substack{n, J \\ m_n^2 > m_{G_0}^2 - t/2}} \frac{2 c_{n,J}^{\pi G}\, P_J(\cos\theta_s)}{(m_n^2 + t/2 - m_{G_0}^2)^{2k+1}} \ge 0.
$$
- **Necessity of finite-spin residues (`C13`):** The infinite-spin-tower toy function $\frac{1}{(m^2 - s)(m^2 - t)}$ violates the positivity above: at $t = 3 m^2 > m^2$, its $s = m^2$ residue is $\frac{1}{1 - 3} = -\frac{1}{2} < 0$ because the Legendre series in $P_J(\cos\theta_s)$ diverges outside the Lehmann ellipse $\lvert t\rvert < m^2$. For genuine large-$N$ QCD poles (each of finite spin $J$), the sum over $J$ at fixed $m_n$ is a finite polynomial and remains strictly positive for every $t > 0$.

*Proof.* Deform $\frac{1}{2\pi i}\oint_{\lvert z'\rvert = \epsilon} \frac{dz'}{z'^{2k+1}} \mathcal{M}_{\pi G}^{(2)}$ to $\infty$; at fixed $t \notin \{m_{t,r}^2\}$, the only finite-$z'$ singularities are simple $s$-channel poles at $z' = m_n^2 + t/2 - m_{G_0}^2$ and $u$-channel poles at $z' = -(m_n^2 + t/2 - m_{G_0}^2)$ (including $m_n = 0$ for the pion), and $\frac{1}{a - z} + \frac{1}{a + z} = \sum_{k=0}^\infty \frac{2 z^{2k}}{a^{2k+1}}$. Verified in `C13` on an explicit finite-spin pole model at $t = 3$ and $t = 1$ (with $m_{G_0} = 1$, including spin-0 and spin-2 $t$-channel poles). $\square$

3. **Quark-only $\bar{T}_q(\mu)$ leading-order sub-bootstrap:** For the traceless spin-2 quark tensor $\bar{T}_q(\mu)$ at fixed $\mu$ (Proposition 4.5(1)), the $2 \times 2$ block $(\bar{T}_q(\mu), \pi\pi)$ scales as $\operatorname{diag}(N N_f, N^{-1})$ with off-diagonal $\operatorname{Im} A_q(s; \mu) = O(N^0)$. Because glueballs are suppressed to $O(N^0 N_f^2)$ in $\langle \bar{T}_q \bar{T}_q \rangle$ and $O(N^{-1})$ in $A_q$, the rescaled $2 \times 2$ matrix is **strictly LO-positive with no glueball pinching required**, obeying $\rho_{2}^{(T_q T_q),(1)}(s; \mu) \cdot \pi^{-1} n_2 \rho_2^{(4\pi),(1)}(s) \ge \frac{1}{24} (\rho_2^{(T_q \pi\pi)}(s; \mu))^2$ at every meson pole (with free-quark UV limit $\rho_2^{(T_q T_q),(1)} = \frac{1}{160\pi^2} + O(a_s)$, [3, Eq. (B.1)], [8, Eq. (4.1)]), coupled to the same planar null constraints $X_{n,\ell}, Y_{n,k}$ as Section 6.3. Adding $\bar{T}_q(\mu)$ as the fourth row/column in $D_M^{(4)} \mathcal{B}_2^{(4)} D_M^{(4)}$ directly correlates $A_q(s; \mu)$ and $A(s)$ on every spin-2 meson pole without introducing a separate dispersion system.

### 5.7 Master Specification Table: Amplitudes, Channels, and Subtractions

Table 5.1 summarizes the correlators and scattering amplitudes entering the formulated large-$N$ stress-tensor bootstrap to yield conditional $O(1)$ constraints on pion GFFs.

| Observable | Required $N$-order | Flavor / Spin | Regge / UV input | Subtractions (IR cutoff) | Role in bootstrap |
|---|---|---|---|---|---|
| $\Pi_2(s)$ in $\langle TT \rangle$ | $N^2$ ($\Pi_2^{(0)}$) & $N N_f$ ($\Pi_2^{(1)}$) | Singlet, $J = 2$ | $\rho_2^{(TT)} \to \frac{n_g}{80\pi^2} + \frac{N N_f}{160\pi^2}$ | 3 on $s^2 \Pi_2$ (1 on $\Pi_2$, removes $C^2$); $p \ge 1$ | Bounds $f_{G,2}^2$ (LO) and $f_{M,2}^2$ (NLO, via $W_G^2$) |
| $\Pi_0(s)$ in $\langle TT \rangle$ | $N^2$ ($\Pi_0^{(0)}$) & $N N_f$ ($\Pi_0^{(1)}$) | Singlet, $J = 0$ | $\rho_0^{(TT)} \sim \frac{\beta_0^2 a_s^2 n_g}{48\pi^2} \sim \ln^{-2} s$ | 2 on $s^2 \Pi_0$ (0 on $\Delta\Pi_0^{(0)}$, $p = 0$); 3 for $p \ge 1$ | Bounds $f_{G,0}^2$ (incl. $\Delta a_{0,0}^{(0)}$) and $f_{M,0}^2$ |
| $F_2(s) = A(s)$ | $N^0$ ($M^0 + G$) | $\delta^{ab}$, $J = 2$ | $O(s^{-1} \ln^{-1} s)$ | 0 ($F_2(0) = 1$, plus $k = -1$ superconv.) | Target tensor pion GFF ($L_{12}, A''(0), \dots$) |
| $F_0(s) = -\Theta_\pi/s$ | $N^0$ ($M^0 + G$) | $\delta^{ab}$, $J = 0$ | $O(s^{-1} \ln^{-2} s)$ | 0 ($F_0(0) = 1$, plus $k = -1$ superconv.) | Target scalar pion GFF ($3 L_{11} + L_{12}, \dots$) |
| Planar $\pi\pi \to \pi\pi$ ($M^{(1)}$) | $N^{-1}$ | Single-trace, all $J \ge 0$ | $\lvert M^{(1)}\rvert = o(\lvert s\rvert)$ fixed $u, t$ ($\alpha_\rho(0) < 1$) | 1 ($q \ge 1$; $g_{1,0}^{(1)} = \frac{1}{2\hat{f}_\pi^2}$, no IR cut) | Bounds $g_{M\pi\pi}^2$ + null constraints $X_{n,\ell}, Y_{n,k}$ |
| Elastic $\pi\pi \to \pi\pi$ ($\mathcal{T}_{aaaa}^{(2)}$, $T^{\mathrm{opt}}$) | $N^{-2}$ | Full-crossing, even $J \ge 0$ | $\lvert \mathcal{T}^{(2)}\rvert = o(\lvert s\rvert^2)$ fixed $t \le 0$ ($\alpha_{\mathbb{P}}(0) < 2$) | 2 ($q \ge 2$ even; **IR arc** $4 m_{\eta'}^2 \ll \mu_{\mathrm{IR}}^2 \ll M^2$) | Bounds $g_{G\pi\pi}^2$ (via $\widetilde{W}_M^2$); STU nulls require IR-cut/meson-shift terms (idealized limit in Sec. 6.4) |
| $G_0 G_0 \to G_0 G_0$, $F_J^{(G)}$ *(optional tightening)* | $N^{-2}$, $N^0$ | Singlet, even $J \ge 0$ | $\alpha_{\mathbb{P}}(0) < 2$; $F_J^{(G)}$ decay | 2 on $T_{G_0 G_0}$ ($s+t+u = 4 m_{G_0}^2$); 0 on $F_2^{(G)}$, 1 on $\Theta_G$ ($\Theta_G(0) = -2 m_{G_0}^2$) | Massive STU nulls (not certified here; cf. [2]) + $3 \times 3$ Schur tightening ($s > 4 m_{G_0}^2$) |
| $\pi\pi \to G_0 G_0$ *(optional tightening)* | $N^{-2}$ (meromorphic) | Singlet, even $J \ge 0$ | $\alpha_0(t)$ fixed $s$; $o(\lvert s\rvert^2)$ | 2 (meromorphic at $O(N^{-2})$; $t, u = 0$ pion poles) | Off-diagonal entry of $3 \times 3$ $\mathcal{B}_J^{(3)}$ ($s > 4 m_{G_0}^2$) |
| $\pi G_0 \to \pi G_0$ *(optional tightening)* | $N^{-2}$ (meromorphic) | $\delta^{ab}$, all $J$ ($s$); singlet ($t$) | $o(\lvert s\rvert^{2k})$ fixed $t$, $2k > \alpha_0(t)$ | $2k$ ($k \ge 1$; no IR cut at $O(N^{-2})$) | Direct cut-free bound on $\hat{g}_{G_0\pi\pi}^2$ ($s = 0$ pole) |
| $\langle \bar{T}_q \bar{T}_q \rangle$, $A_q(s; \mu)$ *(optional quark split)* | $N N_f$, $N^0$ | Singlet, $J = 2$ | $\frac{N N_f}{160\pi^2}$; $O(s^{-1} \ln^{-1} s)$ | 3 on $s^2 \Pi_2^{(T_q)}$; 0 on $A_q$ | Glueball-free LO bound on $A_q(s; \mu)$ + $4 \times 4$ block |

*(Minimum core system for total pion GFF bounds: the first **six** rows; rows 7--10 provide additional constraints and cut-free checks on $g_{G_0\pi\pi}^2$ and the quark fraction $A_q$, formulated here without running a joint multi-channel optimization.)*

---

## 6. UV Subtractions, Moment Reachability, and Conditional Single-Sector GFF Bounds

### 6.1 Moment Reachability Criterion $2k \ge p + q$

In either sector $X \in \{M, G\}$ (with mass gap $M_X > 0$, spectral densities $\rho_{J,X}^{(TT)}, \rho_{J,X}^{(T\pi\pi)}, \rho_{J,X}^{(4\pi)}$ obeying $(\rho_{J,X}^{(T\pi\pi)})^2 \le c_{J,X}^{-1} \rho_{J,X}^{(TT)} \cdot \pi^{-1} n_J \rho_{J,X}^{(4\pi)}$), define the moments
$$
b_{J,k}^{(X)} = \int_{M_X^2}^\infty \frac{dx}{x^{k+1}}\, \rho_{J,X}^{(T\pi\pi)}(x), \qquad
a_{J,p}^{(X)} = \int_{M_X^2}^\infty \frac{dx}{x^{p+1}}\, \rho_{J,X}^{(TT)}(x), \qquad
\mu_{J,r}^{(X)} = \int_{M_X^2}^\infty \frac{dx}{x^{r+1}}\, \frac{n_J \rho_{J,X}^{(4\pi)}(x)}{\pi}.
$$

**Theorem 6.1 (Reachability of GFF moments at $\Lambda = \infty$).** For any integers $k \ge 0$ and $p, r$ such that $a_{J,p}^{(X)}$ and $\mu_{J,r}^{(X)}$ converge and satisfy $p + r \le 2k$ (taking $x^{-(2k - p - r)} \le M_X^{-2(2k - p - r)}$ on $[M_X^2, \infty)$), Cauchy--Schwarz gives
$$
\big\lvert b_{J,k}^{(X)} \big\rvert^2 \le \frac{c_{J,X}^{-1}}{M_X^{2(2k - p - r)}}\, a_{J,p}^{(X)}\, \mu_{J,r}^{(X)}.
$$
Combining this with the minimal convergent infinite-cutoff subtraction indices $(p_{\min}, q_{\min})$ (under (A1)--(A5)) yields the reachability table for $b_{J,k} = b_{J,k}^{(M)} + b_{J,k}^{(G)}$ at $\Lambda = \infty$:

| Sector & Spin | $p_{\min}$ ($\Pi_J$) | $q_{\min}$ ($\pi\pi$) | Minimal $k = \lceil (p_{\min}+q_{\min})/2 \rceil$ | Status of $k = 1$ (radii, $L_{11}, L_{12}$) | Status of $k \ge 2$ ($A'', D'', \dots$) |
|---|---|---|---|---|---|
| Meson $J = 0$ | $1$ | $1$ ($g_{1,0}^{(1)} = \frac{1}{2\hat{f}_\pi^2}$) | **$1$** | Bounded: $\lvert b_{0,1}^{(M)}\rvert \le \sqrt{6 a_{0,1}^{(1),M}}/\hat{f}_\pi$ | Bounded (and joint with $J=2$) |
| Meson $J = 2$ (and $A_q$) | $1$ | $1$ ($g_{1,0}^{(1)} = \frac{1}{2\hat{f}_\pi^2}$) | **$1$** | Bounded: $\lvert b_{2,1}^{(M)}\rvert \le \sqrt{12 a_{2,1}^{(1),M}}/\hat{f}_\pi$ | Bounded, **sharpened by nulls** (Thm. 6.3) |
| Glueball $J = 0$ | **$0$** ($\Delta a_{0,0}^{(0)}$) | $2$ (even, IR arc) | **$1$** | **Bounded**: $\lvert b_{0,1}^{(G)}\rvert \le \sqrt{3 \Delta a_{0,0}^{(0)} \mu_{0,2}^{(G)}}$ | Bounded (also via $a_{0,1}^{(0)}$ for $k \ge 2$) |
| Glueball $J = 2$ | $1$ ($a_{2,1}^{(0)}$) | $2$ (even, IR arc) | **$2$** | **Unbounded** at $\Lambda = \infty$ (Thm. 6.2) | Bounded via $\mu_{2,r}^{(G)} \le M_G^{-2(r-2)} g_{2,0}^{(G)}$ (Sec. 6.4 is approx. only) |
| **Combined $F_0$** | — | — | **$1$** | **Bounded** at $\Lambda = \infty$ ($\langle r^2 \rangle_S$, $3 L_{11}+L_{12}$) | Bounded at $\Lambda = \infty$ |
| **Combined $F_2 = A$** | — | — | **$2$** | Needs FESR ($p \le 0$) or $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$ | Bounded at $\Lambda = \infty$ ($A'', D''$) |

Note also that $k = 0$ ($b_{J,0} = F_J(0) = 1$) is never bounded from above by $\Lambda = \infty$ moments ($2k = 0 < p_{\min} + q_{\min}$); instead, imposing a finite UV cutoff $\Lambda$ (FESR with $m = -1$ or $m = 0$ on $\Pi_J$, giving $p = 0$ or $-1$) together with $F_J(0) = 1$ yields a **lower** bound on the combined product of low-energy couplings and spectral moments (Corollary 6.5).

### 6.2 Unboundedness of $b_{2,1}^{(G)}$ at $\Lambda = \infty$ and Two Ways to Bound It

Because $p_{\min} = 1$ for $\Pi_2^{(0)}$ and $q_{\min} = 2$ for $\mathcal{T}_{aaaa}^{(2)}$, the glueball tensor radius $b_{2,1}^{(G)}$ misses $2k \ge p + q$ by a single unit ($2 < 3$). Let $F_{2,G}(s) \equiv \int_{M_G^2}^\infty \frac{dx}{x - s}\rho_{2,G}^{(T\pi\pi)}(x)$ denote the glueball-sector contribution to the *pion* GFF $F_2(s)$ (distinct from the $G_0 G_0$ GFF $F_2^{(G)}(s)$ of Section 1.3). One might ask whether additional constraints — namely the uniform pQCD-like Adler-function bound $\sup_{Q^2 > 0} Q^2 \Pi_2^{(0)\prime}(-Q^2) \le C_2$, full $s \leftrightarrow t \leftrightarrow u$ crossing symmetry of the massless-pion ($s + t + u = 0$) amplitude $\mathcal{T}_{aaaa}^{(2)}$ with $\alpha_{\mathbb{P}}(0) = 0 < 2$, the Ward identity $F_{2,G}(0) = 1$, and exact superconvergence $F_{2,G}(s) = O(s^{-2})$ ($\sum r_j = 0$) — suffice to bound $b_{2,1}^{(G)}$. The following explicit witness proves they do **not** (even in the idealized cut-free, meson-shift-free setting, allowing infinite degenerate spin towers at each shell).

**Theorem 6.2 (Unboundedness of $b_{2,1}^{(G)}$ at $\Lambda = \infty$; boundedness under $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$ or finite $\Lambda$).**
1. **Unboundedness under $q_{\min} = 2$ (`C12`):** For every integer $K \ge 4$ (setting $M_G = 1$), consider the $(K+2)$-shell model with squared masses $m_j^2 = 2^j$ ($j = 0, \dots, K$) and $m_{K+1}^2 = 2^{K+2}$, spectral density $\rho_2^{(0)}(x) = \sum_{j=0}^{K+1} m_j^2\, \delta(x - m_j^2)$, and crossing-symmetric amplitude
$$
\mathcal{T}^{(G)}(s, t, u) = \frac{1}{K + 2} \sum_{j=0}^{K+1} m_j^4\, M_{stu}\!\left(\frac{s}{m_j^2}, \frac{t}{m_j^2}, \frac{u}{m_j^2}\right), \qquad
M_{stu}(s, t, u) \equiv \frac{1}{(1 - s)(1 - t)(1 - u)}.
$$
Then for **every** $K \ge 4$:
   - $a_{2,1}^{(0)} = \sum_{j=0}^{K+1} m_j^{-2} < 2$, and the Euclidean Adler function obeys the **uniform** bound $\sup_{Q^2 > 0} Q^2 \Pi_2^{(0)\prime}(-Q^2) = \sup_{Q^2 > 0} \sum_{j=0}^{K+1} \frac{Q^2 m_j^2}{(m_j^2 + Q^2)^2} < 4$;
   - $\mathcal{T}^{(G)}$ is strictly $s \leftrightarrow t \leftrightarrow u$ crossing symmetric, falls as $O(\lvert s\rvert^{-2})$ at fixed $t$, has strictly positive even-spin partial-wave residues $c_J^{stu} = \frac{4}{3}(2J+1) Q_J(3) > 0$ (with $c_2^{stu} = \frac{20}{3} Q_2(3) \in (0.0363778, 0.0363779)$ and $\sum_{J\text{ even}} c_J^{stu} = \frac{1}{2}$), satisfies all massless ($s + t + u = 0$) $stu$ null constraints $N_{n,\ell} = 0$, and has $g_{2,0}^{(G)} = \frac{1}{2}[s^2]\mathcal{T}^{(G)}(s, 0, -s) = \frac{1}{2}$ identically;
   - setting $s_K \equiv \sqrt{6 c_2^{stu}/(K+2)}$ (so the unitarity ceiling at shell $j$ is $r_{j,\max} = s_K m_j^4$), choosing $r_j = \frac{1}{2} s_K m_j^4$ for $j = 0, \dots, K - 1$, and solving the $2 \times 2$ linear system $r_K / 2^K + r_{K+1} / 2^{K+2} = 1 - \sum_{j=0}^{K-1} r_j / 2^j$ and $r_K + r_{K+1} = -\sum_{j=0}^{K-1} r_j$ yields a form factor $F_{2,G}(s) = \sum_{j=0}^{K+1} \frac{r_j}{m_j^2 - s}$ obeying **strict** pointwise unitarity $\lvert r_j\rvert < r_{j,\max}$ for all $j = 0, \dots, K+1$ (with $r_K / r_{K,\max} \to -\frac{11}{18}$ and $r_{K+1} / r_{K+1,\max} \to +\frac{1}{36}$ as $K \to \infty$), exact $F_{2,G}(0) = 1$, and exact superconvergence $\sum_{j=0}^{K+1} r_j = 0$ (hence $F_{2,G}(s) = O(s^{-2})$ for each fixed $K$), while
$$
b_{2,1}^{(G)} = \sum_{j=0}^{K+1} \frac{r_j}{m_j^4} = \frac{K}{2} s_K + O(K^{-1/2}) = \frac{\sqrt{6 c_2^{stu}}}{2} \sqrt{K} + O(K^{-1/2}) \;\longrightarrow\; +\infty
$$
(specifically $b_{2,1}^{(G)} > 2.2859$ at $K = 100$, verified in `C12`). Notice $K \sim \log_2(\Lambda_{\max}^2 / M_G^2)$, so $b_{2,1}^{(G)}$ grows as $\sqrt{\ln(\Lambda_{\max}/M_G)}$ with the cutoff $\Lambda_{\max}$. (Imposing a *uniform-in-$K$* UV form-factor bound $\lvert F_{2,G}(-Q^2)\rvert \le C_F / Q^2$ is excluded here because $\lvert F_{2,G}(-Q^2)\rvert$ reaches $O(2^K/\sqrt{K})$ near $Q^2 \sim 2^K$, showing that either a finite-$\Lambda$ cutoff, a quantitative uniform UV bound on $F_2$, or a sub-quadratic Regge bound is necessary within this constraint set.)
2. **Bounding $b_{2,1}^{(G)}$ via fractional subtraction ($\alpha_{\mathbb{P}}(0) < 2 - \epsilon$) or finite-$\Lambda$ FESR:**
   - If $\sup_{Q^2 > 0} Q^2 \Pi_2^{(0)\prime}(-Q^2) \le C_2$ and $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$ for some $\epsilon \in (0, 1)$, so that the fractional moment $M_{2-\epsilon}^{(G)} \equiv \int_{M_G^2}^\infty \frac{dx}{x^{3-\epsilon}} \frac{n_2 \rho_{2,G}^{(D),(2)}(x)}{\pi} < \infty$, integrating $Q^2 \Pi_2^{(0)\prime}(-Q^2) \le \min(a_{2,1}^{(0)} Q^2, C_2)$ against $(Q^2)^{-1-\epsilon} dQ^2$ on $(0, \infty)$ (splitting at $Q_0^2 = C_2 / a_{2,1}^{(0)}$ and using $\int_0^\infty \frac{u^{-\epsilon}}{(1+u)^2} du = \frac{\pi\epsilon}{\sin(\pi\epsilon)}$) yields
$$
\int_{M_G^2}^\infty \frac{\rho_2^{(0)}(x)}{x^{1+\epsilon}}\, dx \le \frac{\sin(\pi\epsilon)}{\pi \epsilon^2 (1 - \epsilon)} \big(a_{2,1}^{(0)}\big)^\epsilon C_2^{1-\epsilon},
\qquad
\big\lvert b_{2,1}^{(G)} \big\rvert^2 \le \frac{6 \sin(\pi\epsilon)}{\pi \epsilon^2 (1 - \epsilon)} \big(a_{2,1}^{(0)}\big)^\epsilon C_2^{1-\epsilon}\, M_{2-\epsilon}^{(G)} < \infty.
$$
   - Alternatively, on any finite interval $[\mu_{\mathrm{IR}}^2, \Lambda^2]$ (with $\Lambda > \Lambda_{\mathrm{QCD}}$, pairing a finite-$\Lambda$ FESR $a_{2,0}^{(0)}(\Lambda) \equiv \int_{M_G^2}^{\Lambda^2} \frac{dx}{x} \rho_2^{(0)}(x) \sim \frac{1}{80\pi^2}\ln(\Lambda^2/M_G^2)$ with $\mu_{2,2}^{(G)}(\Lambda) \equiv \int_{M_G^2}^{\Lambda^2} \frac{dx}{x^3}\frac{n_2 \rho_{2,G}^{(D),(2)}(x)}{\pi}$), Cauchy--Schwarz immediately bounds $\lvert b_{2,1}^{(G)}(\Lambda)\rvert^2 \le 6\, a_{2,0}^{(0)}(\Lambda)\, \mu_{2,2}^{(G)}(\Lambda)$ (exhibiting the $\sqrt{\ln(\Lambda/M_G)}$ growth matching Part (1)), while a quantitative UV form-factor bound $\lvert \rho_2^{(T\pi\pi)}(x)\rvert \le C_{\mathrm{UV}} / (x \ln^2(x/\Lambda_{\mathrm{QCD}}^2))$ for $x > \Lambda^2$ bounds the tail $\int_{\Lambda^2}^\infty \frac{\lvert \rho_2^{(T\pi\pi)}(x)\rvert}{x^2} dx \le \frac{C_{\mathrm{UV}}}{2 \Lambda^4 \ln^2(\Lambda^2/\Lambda_{\mathrm{QCD}}^2)}$ (cf. the FESR + UV-matching strategy of [3, Eqs. (C.22)--(C.23)], unrefereed context only).

*Proof of Part (1) details.* For any $Q^2 > 0$, choose $m \in \mathbb{Z}$ with $2^m \le Q^2 < 2^{m+1}$ and set $x_j = 2^j / Q^2$. For $j \le m$, $x_j \le 1$ so $\frac{x_j}{(1+x_j)^2} \le x_j \le 2^{j-m}$; for $j \ge m + 1$, $x_j > 1$ so $\frac{x_j}{(1+x_j)^2} < x_j^{-1} < 2^{m+1-j}$. Summing over all $j \ge 0$ gives $\sum_{j=0}^{K+1} \frac{x_j}{(1+x_j)^2} < \sum_{\ell=0}^\infty 2^{-\ell} + \sum_{\ell=0}^\infty 2^{-\ell} = 4$. Solving the $2 \times 2$ system with $\sum_{j=0}^{K-1} 2^j = 2^K - 1$ and $\sum_{j=0}^{K-1} 4^j = (4^K - 1)/3$ gives
$$
\frac{r_K}{s_K 4^K} = -\frac{2}{3}(1 - 2^{-K}) + \frac{1}{18}(1 - 4^{-K}) + \frac{4}{3 s_K 2^K} \;\xrightarrow{K\to\infty}\; -\frac{11}{18},
$$
$$
\frac{r_{K+1}}{16 s_K 4^K} = +\frac{1}{24}(1 - 2^{-K}) - \frac{1}{72}(1 - 4^{-K}) - \frac{1}{12 s_K 2^K} \;\xrightarrow{K\to\infty}\; +\frac{1}{36}.
$$
Since $s_K = \Theta(K^{-1/2})$, the $2^{-K}/s_K$ terms vanish exponentially; exact rational interval checks for $K \in \{4, 10, 20, 40, 100\}$ plus monotonicity confirm $\lvert r_K\rvert < r_{K,\max}$ and $\lvert r_{K+1}\rvert < r_{K+1,\max}$ for every $K \ge 4$ (specifically for $K \ge 4$, $s_K 2^K > \frac{16}{\sqrt{6}} \sqrt{0.218} > 3.04$, so $\frac{4}{3 s_K 2^K} < 0.439$ and $r_K / r_{K,\max} \in (-0.62, -0.12)$, while $r_{K+1}/r_{K+1,\max} \in (-0.01, +0.03)$). Finally, $b_{2,1}^{(G)} = \frac{K}{2} s_K + s_K (\frac{r_K}{r_{K,\max}} + \frac{r_{K+1}}{r_{K+1,\max}}) = \frac{K}{2} s_K + O(K^{-1/2})$. $\square$

### 6.3 Exact Planar Null-Constraint Bounds on Meson-Sector GFF Moments (Single Sector)

Working strictly inside the existing single-sector planar large-$N$ pion bootstrap framework of [4] (and, for isolated-$\rho$ spin-2 maximization, [16]), define the positive planar spectral measure $d\mu_J^{(M)}(x) \equiv \frac{n_J \rho_J^{(4\pi),(1)}(x)}{\pi x}\, dx$ on $x \in [M^2, \infty)$, put $y \equiv M^2 / x \in (0, 1]$, and write $\langle f(y, J) \rangle_M \equiv \sum_{J=0}^\infty \int_{M^2}^\infty d\mu_J^{(M)}(x)\, f(M^2/x, J)$. By assumption (A3), fixed-$u$ once-subtracted dispersion of $M^{(1)}(s, u) = M^{(1)}(u, s)$ gives $m_{a,b} \equiv \frac{1}{a! b!}\partial_s^a \partial_u^b M^{(1)}(0, 0) = M^{-2(a+b)} \langle y^{a+b} P_{J,b} \rangle_M$ for all $a \ge 1, b \ge 0$, where $P_{J,\ell} \equiv \frac{2^\ell}{\ell!} P_J^{(\ell)}(1) = \frac{1}{(\ell!)^2}\prod_{r=0}^{\ell-1}(u - r(r+1))$ with $u = J(J+1)$ (in particular $g_{q,0}^{(1)} = m_{q,0} = M^{-2q} \langle y^q \rangle_M$, and $g_{1,0}^{(1)} = \frac{1}{2\hat{f}_\pi^2}$). Crossing $m_{a,b} = m_{b,a}$ and fixed-$t$ ($u = -s - t$) once-subtracted dispersion yield the two infinite families of planar null constraints [4, Eqs. (3.11), (3.16)] (precisely $n - 1$ linearly independent constraints at each level $n \ge 2$, verified for $n = 2, \dots, 6$ in `C09`):
$$
X_{n,\ell}(J) = P_{J, n-\ell} - P_{J, \ell} \quad \Big(1 \le \ell \le \lfloor \tfrac{n-1}{2}\rfloor\Big),
$$
$$
Y_{n,k}(J) = \sum_{a=0}^k (-1)^{n-a}\binom{n-a}{k-a} P_{J, n-a}^{\star} - (-1)^J \left[ P_{J, n-k} + \sum_{i=0}^{n-k} (-1)^{n-i}\binom{n-i}{k} P_{J,i} \right] \quad \Big(1 \le k \le \lfloor \tfrac{n}{2}\rfloor\Big),
$$
where $P_{J,n}^{\star} \equiv 1$ for $a = 0$ (using $m_{0,n} = m_{n,0}$) and $P_{J, n-a}^{\star} \equiv P_{J, n-a}$ for $a \ge 1$, obeying $\langle y^n X_{n,\ell}(J) \rangle_M = \langle y^n Y_{n,k}(J) \rangle_M = 0$. Explicitly (`C09`),
$$
Y_{2,1}(J) = \begin{cases} -u, & J\text{ even}, \\ 4 - u, & J\text{ odd}, \end{cases} \qquad
X_{3,1}(J) = \frac{u^2}{4} - \frac{3u}{2}, \qquad
X_{3,1}(J) - Y_{3,1}(J) = \begin{cases} u, & J\text{ even}, \\ 6 - 3u, & J\text{ odd}. \end{cases}
$$

To certify $\langle (w_0 \delta_{J,0} + w_2 \delta_{J,2}) y^r \rangle_M \le C \langle y^q \rangle_M$ for **all** $y \in (0, y_{\max}]$ and **all** $J \in \mathbb{Z}_{\ge 0}$, it suffices to exhibit exact rational multipliers $\alpha_i \in \mathbb{Q}$ such that
$$
\Phi(y, J) \equiv C + \sum_i \alpha_i\, y^{n_i - q} Z_i(J) - (w_0 \delta_{J,0} + w_2 \delta_{J,2}) y^{r - q} \ge 0 \qquad \forall y \in [0, y_{\max}],\; \forall J \in \mathbb{Z}_{\ge 0}
$$
(plus $\Phi_{\rho} = C + \sum_i \alpha_i Z_i(1) \ge 0$ when an isolated $\rho$ meson sits at $y = 1, J = 1$ with continuum gap $y \le y_{\max} = m_\rho^2 / M'^2$). For $J < J_0$, we certify $\Phi(y_{\max} t, J) \ge 0$ on $t \in [0, 1]$ by exact dyadic Bernstein subdivision over $\mathbb{Q}$; for the infinite spin tail $J \ge J_0$, we treat even and odd $J$ separately, substitute the shifted Casimir $u = J_{\mathrm{start}}(J_{\mathrm{start}} + 1) + w$ ($w \ge 0$), and certify that **every** $w^m$ coefficient polynomial in $t \in [0, 1]$ is nonnegative via exact Bernstein coefficients (`C09`--`C10`). Because $w \ge 0$ and $t \in [0, 1]$, this certifies infinitely many spins and the entire continuum $y \in (0, y_{\max}]$ with zero floating-point arithmetic.

**Theorem 6.3 (Exact planar spin-2 and joint $(J=0, J=2)$ bounds).** Let $w_{J_0, r} \equiv \langle \delta_{J, J_0} y^r \rangle_M$. Under (A1)--(A3):
1. **Closed-form $n_{\max} = 2$ and $n_{\max} = 3$ joint bounds (`C09`):** For all integers $r \ge 2$ (and with $q = 2, r = 2$ at $n_{\max} = 2$),
$$
w_{0,2} + 4 w_{2,2} \le \langle y^2 \rangle_M = M^4 g_{2,0}^{(1)}, \qquad
w_{0,r} + 5 w_{2,r} \le \langle y \rangle_M = M^2 g_{1,0}^{(1)} = \frac{M^2}{2 \hat{f}_\pi^2}.
$$
In particular, $\kappa_{1,r}^{(M)} \equiv \sup w_{2,r} / \langle y \rangle_M \le \frac{1}{4}$ at $n_{\max} = 2$ and $\kappa_{1,r}^{(M)} \le \frac{1}{5}$ at $n_{\max} = 3$ for every $r \ge 2$.
2. **Closed-form isolated-$\rho$ bound ($n_{\max} = 2$, `C09`):** If a single isolated $J = 1$ ($\rho$) pole sits at $m_\rho$ and all remaining resonances (including all $J = 0, 2$ states) have mass $m \ge M' \ge m_\rho$, then for every $r \ge 2$,
$$
M'^{2(r-1)} \left\langle \frac{\delta_{J,0}}{x^r} \right\rangle_M + M'^{2(r-2)} (3 m_\rho^2 + M'^2) \left\langle \frac{\delta_{J,2}}{x^r} \right\rangle_M \le g_{1,0}^{(1)} = \frac{1}{2 \hat{f}_\pi^2},
$$
so $\left\langle \frac{\delta_{J,2}}{x^r} \right\rangle_M \le \frac{g_{1,0}^{(1)}}{M'^{2(r-2)}(3 m_\rho^2 + M'^2)}$.
3. **Exact-rational higher-order certificates (`C10`):** Table 6.1 lists the 10 exact-rational certified upper bounds on $w_{2,r} / \langle y \rangle_M$ (in units $M = 1$, or $m_\rho = 1$ with gap $M'^2 = 1/y_{\max}$), each verified for all $y$ and all $J \ge 0$ in `verify.py` (with explicit rational multipliers $\alpha_i$ embedded directly in `check_c10_planar_certificates`).

| Case | $(q, r)$ | $n_{\max}$ | Gap $M'^2 / m_\rho^2$ | Tail $J_0$ | Certified rational upper bound $C$ | Decimal |
|---|---:|---:|---|---:|---|---|
| General (`q1r2_n2`) | $(1, 2)$ | $2$ | $1$ | $6$ | $1/4$ | $0.250000$ |
| General (`q1r2_n3`) | $(1, 2)$ | $3$ | $1$ | $6$ | $1/5$ | $0.200000$ |
| General (`q1r2_n4`) | $(1, 2)$ | $4$ | $1$ | $12$ | $96071/500000$ | $0.192142$ |
| General (`q1r2_n5`) | $(1, 2)$ | $5$ | $1$ | $14$ | $178971/1000000$ | $0.178971$ |
| General (`q1r2_n6`) | $(1, 2)$ | $6$ | $1$ | $14$ | $88961/500000$ | $0.177922$ |
| General (`q1r3_n4`) | $(1, 3)$ | $4$ | $1$ | $10$ | $35857/200000$ | $0.179285$ |
| General (`q1r3_n6`) | $(1, 3)$ | $6$ | $1$ | $14$ | $35571/200000$ | $0.177855$ |
| Isolated $\rho$ (`n2`, analytic) | $(1, 2)$ | $2$ | $M'^2 \ge 1$ | $6$ | $1/(3 + M'^2)$ | e.g. $0.173913$ ($M'^2 = 11/4$) |
| Isolated $\rho$ (`rho2_q1r2_n5`) | $(1, 2)$ | $5$ | $2$ | $16$ | $73261/500000$ | $0.146522$ |
| Isolated $\rho$ (`rho11_4_q1r2_n5`) | $(1, 2)$ | $5$ | $11/4$ | $18$ | $129137/1000000$ | $0.129137$ |
| Isolated $\rho$ (`rho3_q1r2_n5`) | $(1, 2)$ | $5$ | $3$ | $18$ | $124241/1000000$ | $0.124241$ |
| Isolated $\rho$ (`rho4_q1r2_n5`) | $(1, 2)$ | $5$ | $4$ | $20$ | $107583/1000000$ | $0.107583$ |
| Isolated $\rho$ (`rho11_4_q1r3_n5`) | $(1, 3)$ | $5$ | $11/4$ | $18$ | $46977/1000000$ | $0.046977$ |
| **Near-sharp witness** ($M_{su\text{-pole}} - J=0$) | $(1, r)$ | $\infty$ | $1$ | — | $\dfrac{65\ln 2 - 45}{1 - \ln 2}$ | $0.1778270654\dots$ |

4. **Near-sharpness and GFF consequence:** The unitary, crossing-symmetric scalar-subtracted $su$-pole amplitude $M_{\mathrm{wit}}(s, u) = \frac{1}{(1-s)(1-u)} - (\ln 2)(\frac{1}{1-s} + \frac{1}{1-u}) - (1 - 2\ln 2)$ [4, Eq. (6.2b)] (shifted by a constant for the Adler zero $M_{\mathrm{wit}}(0,0) = 0$) has partial waves $c_0 = 0$, $c_J = 2(2J+1) Q_J(3) > 0$ ($J \ge 1$), $\langle y^q \rangle_M = 1 - \ln 2$, and $c_2 = 10 Q_2(3) = 65\ln 2 - 45$ (`C09`--`C10`), achieving $\frac{65\ln 2 - 45}{1 - \ln 2} \in (0.1778270654, 0.1778270655)$. Our exact-rational $n_{\max} = 6$ bound $C = 35571/200000 = 0.177855$ sits within **$2.8 \times 10^{-5}$ ($< 0.016\%$)** of this exact witness. Substituting into Theorem 6.1 (under (A5) for the meson-sector total-GFF split) gives, for every $k \ge 2$ and $p \ge 1$ with $r = 2k - p \ge 2$,
$$
\big\lvert b_{2,k}^{(M)} \big\rvert^2 \le \frac{24 C_{1,r}}{M^{2(r-1)}}\, a_{2,p}^{(1),M}\, g_{1,0}^{(1)} = \frac{12 C_{1,r}}{\hat{f}_\pi^2 M^{2(r-1)}}\, a_{2,p}^{(1),M}
$$
(and identically, without requiring (A5), for the quark-only GFF moments $b_{2,k}^{(T_q)}(\mu)$ with $a_{2,p}^{(1),M}$ replaced by the LO-positive $a_{2,p}^{(T_q T_q),(1)}(\mu)$). For $r = 3$ ($k = 2, p = 1$), $\sqrt{24 C_{1,3}} = \sqrt{106713/25000} < 2.06604$ (vs witness $> 2.065877$), tightening the trivial Cauchy--Schwarz coefficient $2\sqrt{6} \approx 4.899$ by a factor **$> 2.37\times$** (and $> 5.62\times$ in $\lvert b_{2,2}^{(M)}\rvert^2$). With an isolated $\rho$ and gap $M'^2 / m_\rho^2 = 11/4$ (chosen near the physical QCD ratio $m_{f_2}^2 / m_\rho^2 \approx (1.65)^2$ used in [16, Sec. 4.1, Eq. (4.1)], which bounds the single-pole coupling $\tilde{g}_{f_2}^2$ numerically rather than the full moment $w_{2,r}$), $C_{1,3} \le 46977/1000000$ tightens $\lvert b_{2,2}^{(M)}\rvert^2$ by **$> 21.2\times$** relative to $1/m_\rho^4$ (and $> 2.81\times$ relative to $1/M'^4$).

*Proof of Parts (1)--(2).* For $n_{\max} = 2$ (including isolated $\rho$ with gap $M' \ge m_\rho = 1$, $y_{\max} = 1/M'^2$), set $\alpha_{2,1} = -\frac{1}{2}$ in $y - \frac{1}{2} y^2 Y_{2,1}(J)$: at $(y=1, J=1)$, $1 - \frac{1}{2}(2) = 0$; for $y \in [0, 1/M'^2]$, $J = 0$ gives $y \ge M'^2 y^2$; $J = 1$ gives $y - y^2 \ge 0$; $J = 2$ gives $y + 3 y^2 \ge (M'^2 + 3) y^2$; and $J \ge 3$ gives $y + \frac{1}{2}\lvert Y_{2,1}(J)\rvert y^2 > 0$. Setting $M' = 1$ and using $y^2$ in place of $y$ proves $w_{0,2} + 4 w_{2,2} \le \langle y^2 \rangle_M$. For $n_{\max} = 3$ ($M = 1$), take $y - \frac{1}{2} y^2 Y_{2,1}(J) + \frac{1}{6} y^3 (X_{3,1}(J) - Y_{3,1}(J))$: $J = 0$ gives $y \ge y^2$; $J = 1$ gives $y(1 - y) \ge 0$; $J = 2$ gives $y + 3 y^2 + y^3 = 5 y^2 + y(1 - y)^2 \ge 5 y^2$; even $J \ge 4$ gives $y + \frac{1}{2} u y^2 + \frac{1}{6} u y^3 > 0$; odd $J \ge 3$ ($u \ge 12$) gives $y + \frac{1}{2} u y^2 (1 - y) - 2 y^2 + y^3 \ge y + 6 y^2 (1 - y) - 2 y^2 + y^3 = y(1 - y)(1 + 5y) \ge 0$. Multiplying the LHS by $y^{r-2} \le 1$ extends to all $r \ge 2$. Part (3) is verified by exact Bernstein/shifted-Casimir certification in `C10`. $\square$

### 6.4 Idealized Massless-Limit ($s+t+u=0$) STU Bounds (Approximation Only; Excluded from Certified Finite-Mass Results)

**Status and approximation warning.** The inequalities in this subsection are derived strictly for an **idealized** fully $s \leftrightarrow t \leftrightarrow u$ symmetric amplitude $\mathcal{A}(s, t, u)$ of **massless** external scalars ($s + t + u = 0$) satisfying $\lvert \mathcal{A}(s, t, -s-t)\rvert = o(\lvert s\rvert^2)$ at fixed $t$ near $0$, analytic near $s = t = u = 0$, with a strictly nonnegative even-spin spectral density supported on $[M_G^2, \infty)$ ($M_G > 0$, no massless cut and no sign-indefinite poles). They are **excluded from the certified finite-mass glueball and full-QCD results** of this paper (and are **not** used in Corollary 6.5):
- **Massive $G_0 G_0 \to G_0 G_0$ ($s + t + u = 4 m_{G_0}^2$):** Theorem 6.4 is **only** a massless-limit ($m_{G_0}/M_G \to 0$, large-$M_G$) approximation, **not** a certified bound at finite $m_{G_0} > 0$. For massive external $G_0$ states, $u = 4 m_{G_0}^2 - s - t$ and $\cos\theta_s = 1 + \frac{2t}{x - 4 m_{G_0}^2}$; shifting to the crossing-symmetric point $s = t = u = \sigma \equiv \frac{4}{3} m_{G_0}^2$ replaces the pole denominator $x$ by $\zeta = x - \sigma$ and rescales the angular variable by $\lambda(x) = \frac{x - \sigma}{x - 4 m_{G_0}^2} = 1 + \frac{8 m_{G_0}^2}{3(x - 4 m_{G_0}^2)}$ (so $1 + \frac{2(\sigma + \hat{t})}{x - 4 m_{G_0}^2} = \lambda(x)(1 + \frac{2\hat{t}}{\zeta})$). These $O(m_{G_0}^2 / (x - 4 m_{G_0}^2))$ mass corrections are **largest near the gap $y = M_G^2 / x = 1$**, which is precisely where the $J = 2$ dual inequality in Theorem 6.4(2) is saturated (vanishing at $y = 1$ for $C = 48581/50000$, and equal to $1/2500$ for $C = 243/250$), while the entire margin below the trivial bound $1$ is only $1 - 48581/50000 = 1419/50000 = 0.02838$ ($2.838\%$, about $3\%$; and $7/250 = 2.8\%$ for $243/250$). Moreover, in pure-glue QCD there is no scale separation $m_{G_0} \ll M_G$: the $0^{++}$ pole at $m_{G_0}^2 < \sigma$ and the lightest $2^{++}$ glueball below $4 m_{G_0}^2$ are sub-threshold states with $x - 4 m_{G_0}^2 < 0$, and at $t = \sigma$ both the $0^{++}$ pole (since $m_{G_0}^2 - \sigma = -\frac{1}{3} m_{G_0}^2 < 0$) and any sub-threshold $2^{++}$ pole with $\sigma < m_{G_2}^2 < 4 m_{G_0}^2$ and $\lvert \lambda \rvert < 1/\sqrt{3}$ (since $m_{G_2}^2 - \sigma > 0$ and $P_2(\lambda) < 0$) contribute negatively to the $z^2$ coefficient (cf. [2, Secs. 5.1--5.2, Eq. (5.7), App. F], unrefereed context only). Massive $G_0 G_0$ null-constraint bounds are not derived or certified here.
- **Massless-pion $\mathcal{T}_{aaaa}^{(2)}$ ($s + t + u = 0$):** Although the external pions are massless, the full QCD amplitude $\mathcal{T}_{aaaa}^{(2)}$ at $O(N^{-2})$ contains the massless $2\pi$ cut starting at $s = 0$ (plus the $\eta'\eta'$ cut at $4 m_{\eta'}^2$ and heavier two-meson cuts) as well as the sign-indefinite NLO meson-pole $\delta, \delta', \mathrm{Pf}$ shifts (Section 4.3). Because the isolated glueball-pole sum is not proved to be separately crossing-symmetric and $o(\lvert s\rvert^2)$ without those pieces (and tree-level null constraints at $s = t = u = 0$ hold only modulo low-energy EFT loops [14, Sec. 3.4]), Theorem 6.4 applies to $\mathcal{T}_{aaaa}^{(2)}$ only in the idealized gapped, cut-free, meson-shift-free approximation (such as the toy witness of Section 7.1).

Within this idealized massless ($s + t + u = 0$) gapped model (with even $J \ge 0$, $y = M_G^2 / x \in (0, 1]$, and positive measure $\langle f(y, J) \rangle_{\mathrm{STU}}$ giving $g_{2m,0}^{\mathrm{STU}} = \frac{1}{2}[s^{2m}]\mathcal{A}(s, 0, -s) = M_G^{-4m}\langle y^{2m}\rangle_{\mathrm{STU}}$), eliminating the Wilson coefficients of $\sum g_{p,q}(s^2+t^2+u^2)^p(stu)^q$ from $[z^{2k} t^m]\mathcal{A} = 2 M_G^{-2(2k+m)} \langle y^{2k+m} \sum_{i=0}^m P_{J,i} (-1)^{m-i} 2^{-(m-i)} \binom{2k+m-i}{m-i} \rangle_{\mathrm{STU}}$ yields the first three massless $d = 4$ STU null constraints at $n = 4, 5, 6$, matching [14, Eqs. (2.23), (3.29)] up to overall factor $-1/2$ (`C11`, verified via exact rational intervals on $M_{stu}$):
$$
N_{4,1}(u) = -u(u - 8), \qquad
N_{5,1}(u) = -u(2 u^2 - 43 u + 150), \qquad
N_{6,1}(u) = -u(u - 12)(u^2 - 32 u + 204),
$$
obeying $\langle y^n N_{n,1}(J(J+1)) \rangle_{\mathrm{STU}} = 0$.

**Theorem 6.4 (Idealized massless-limit $s+t+u=0$ STU bounds; approximation only for $G_0 G_0$).** Let $\mathcal{A}(s, t, u)$ satisfy the idealized massless ($s + t + u = 0$), gapped ($x \ge M_G^2$), positive-density, twice-subtracted STU hypotheses stated above. Setting $M_G = 1$ and $w_{J_0, r}^{\mathrm{STU}} \equiv \langle \delta_{J, J_0} y^r \rangle_{\mathrm{STU}}$ (and emphasizing that these inequalities are **not** certified bounds for finite-mass $G_0 G_0 \to G_0 G_0$ or full-QCD $\mathcal{T}_{aaaa}^{(2)}$):
1. From $N_{4,1}$ ($N_{4,1}(6) = +12$, $N_{4,1}(20) = -240$, $-N_{4,1}(u) = u(u-8) \ge 240$ for all even $J \ge 4$), $w_{4,4}^{\mathrm{STU}} \le \frac{1}{20} w_{2,4}^{\mathrm{STU}}$ and hence $w_{4,4}^{\mathrm{STU}} \le \frac{1}{21} \langle y^4 \rangle_{\mathrm{STU}} = \frac{1}{21} g_{4,0}^{\mathrm{STU}}$ (`C11`).
2. Using $N_{4,1}$ and $N_{5,1}$ with multipliers $(\alpha_4, -b_5)$ ($\alpha_4, b_5 > 0$), for every $r \ge 4$ (`C11`):
$$
\frac{w_{2,r}^{\mathrm{STU}}}{\langle y^2 \rangle_{\mathrm{STU}}} \le \frac{243}{250} = 0.972 \quad \Big(\alpha_4 = \frac{1}{240},\; b_5 = \frac{1}{10000}\Big),
\qquad
\frac{w_{2,r}^{\mathrm{STU}}}{\langle y^2 \rangle_{\mathrm{STU}}} \le \frac{48581}{50000} = 0.97162 \quad \Big(\alpha_4 = \frac{43}{10000},\; b_5 = \frac{43}{400000}\Big),
$$
which lie only $7/250 = 0.028$ ($2.8\%$) and $1419/50000 = 0.02838$ ($2.838\%$, about $3\%$) below the trivial positivity value $1$.
3. **Why cubic-discriminant checking is essential in the massless model (`C15`, NC4):** Because $N_{4,1} \sim -u^2$ and $-N_{5,1} \sim +2 u^3$, the dual polynomial (writing $t = y \in [0, 1]$) $P(t, u) = C + \alpha_4 t^2(-u^2 + 8u) + b_5 t^3(2 u^3 - 43 u^2 + 150 u)$ achieves a local minimum along the scaling ray $u t \approx \alpha_4 / (3 b_5)$ with small-$t$ barrier $C \ge \frac{\alpha_4^3}{27 b_5^2}$ independent of $t$. A naive linear program truncated at $J \le 40$ returns a spurious bound $C \approx 0.9626$; even at $J = 6$ ($u = 42, t = 1$), the candidate $(C, \alpha_4, b_5) = (963/1000, 201/50000, 63/1250000)$ evaluates to a strictly negative value (rejected in `C15`). By contrast, for both triples in Part (2), $P(t, 0) = C > 0$, $P(t, -\infty) = -\infty$ (since $2 b_5 t^3 > 0$), and $-\operatorname{disc}_u(P(t, u)) / t^6 > 0$ is verified strictly positive for **all** $t \in [0, 1]$ by exact Bernstein coefficients, guaranteeing $P(t, u)$ has only a single real root (strictly negative) and hence $P(t, u) > 0$ for **all** $u \ge 0$ and **all** $t \in [0, 1]$.

*Proof.* At $J = 0$, $P(t, 0) = C > 0$. At $J = 2$ ($u = 6$), $C + (12\alpha_4 - 1) t^2 - 216 b_5 t^3$ is minimized at $t = 1$ (i.e. $y = 1$, since $12\alpha_4 < 1$ and $b_5 > 0$), where it equals $C - 1 + 12\alpha_4 - 216 b_5 \ge 0$ ($1/2500$ for the first triple, $0$ for the second). For all even $J \ge 4$ ($u \ge 20 > 0$) and $t \in (0, 1]$, strict positivity of $-\operatorname{disc}_u(P)/t^6$ on $[0, 1]$ implies $\operatorname{disc}_u(P) < 0$, so $P(t, u)$ has no nonnegative real roots; at $t = 0$, $P(0, u) = C > 0$. Thus $w_{2,r}^{\mathrm{STU}} \le w_{2,4}^{\mathrm{STU}} \le C \langle y^2 \rangle_{\mathrm{STU}}$. $\square$

### 6.5 Corollary: Conditional Triangle-Inequality Bounds on Total Pion GFFs

**Scope and limitations of Corollary 6.5.** The inequalities below are **conditional** and combine **separate single-sector bounds** — the planar pion bounds of Theorem 6.3 (inside the existing large-$N$ pion bootstrap framework [4, 16]) and the separate glueball-sector Cauchy--Schwarz bounds of Theorem 6.1 — solely via $b_{J,k} = b_{J,k}^{(M)} + b_{J,k}^{(G)}$ and the **triangle inequality** (plus the $\chi$PT relations of Section 2.2). **No joint meson--glueball bootstrap computation with mixing is carried out here**: the $2 \times 2$, $3 \times 3$, and $4 \times 4$ matrices, pinched FESRs, Ward identities, superconvergence relations, and explicit mixing parameters $\kappa$ (or near-degenerate doublets) are not simultaneously optimized. Moreover, all bounds below depend on **assumption (A5)** (in addition to (A1)--(A4)) and on **unmeasured** sector-resolved spectral moments ($a_{J,p}^{(1),M}$, $a_{J,p}^{(0)}$, $\Delta a_{0,0}^{(0)}$, and $g_{2,0}^{(G)} \equiv \sum_{J\text{ even}} \mu_{J,2}^{(G)}$, plus finite-$\Lambda$ moments and UV tails in Parts (4)--(5) or $M_{2-\epsilon}^{(G)}$ under $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$). In particular, at $\Lambda = \infty$ the unpinched IR-arc moment $\tilde{g}_2^{(G)}(\mu_{\mathrm{IR}}; 0)$ of Section 5.5 still contains sign-indefinite NLO meson-pole shifts; only the finite-$\Lambda$ pinched arc sum rule (with $\widetilde{W}_M^2$) is nonnegative and bounds the $\widetilde{W}_M^2$-weighted glueball poles below $\Lambda$ once the inner- and outer-circle integrals are supplied. Finally, the massless-limit STU approximation of Theorem 6.4 is **not** invoked in any bound below; in the glueball sector only the trivial positivity inequality $\mu_{J,r}^{(G)} \le M_G^{-2(r-2)} g_{2,0}^{(G)}$ ($r \ge 2$) is used.

**Corollary 6.5 (Conditional combined pion GFF bounds).** Under (A1)--(A5), in terms of the (currently unmeasured) sector-resolved spectral moments $a_{J,p}^{(1),M}$, $a_{J,p}^{(0)}$, $\Delta a_{0,0}^{(0)}$, and $g_{2,0}^{(G)} \equiv \sum_{J\text{ even}} \mu_{J,2}^{(G)}$ (with $\mu_{J,2}^{(G)} \le g_{2,0}^{(G)}$):
1. **Joint $(F_0, F_2)$ meson-sector ellipse:** For every $k \ge 2$ and $p \ge 1$ with $r = 2k - p \ge 2$,
$$
\frac{\big(b_{0,k}^{(M)}\big)^2}{12\, a_{0,p}^{(1),M}} + \frac{5 \big(b_{2,k}^{(M)}\big)^2}{24\, a_{2,p}^{(1),M}} \le \frac{1}{2 \hat{f}_\pi^2 M^{2(r-1)}},
\qquad
\frac{\big(b_{0,2}^{(M)}\big)^2}{12\, a_{0,2}^{(1),M}} + \frac{\big(b_{2,2}^{(M)}\big)^2}{6\, a_{2,2}^{(1),M}} \le g_{2,0}^{(1)}.
$$
2. **Total second derivatives $A''(0) = 2 b_{2,2}$ and $D''(0) = -\frac{2}{3}(b_{2,2} + 2 b_{0,2})$ (at $\Lambda = \infty$):**
$$
\lvert b_{2,2} \rvert \le \frac{\sqrt{12\, C_{1,3}\, a_{2,1}^{(1),M}}}{\hat{f}_\pi M^2} + \frac{\sqrt{6\, a_{2,1}^{(0)}\, g_{2,0}^{(G)}}}{M_G},
\qquad
\lvert b_{0,2} \rvert \le \frac{\sqrt{6\, a_{0,1}^{(1),M}}}{\hat{f}_\pi M^2} + \frac{\sqrt{3\, a_{0,1}^{(0)}\, g_{2,0}^{(G)}}}{M_G},
$$
with $C_{1,3} \le 35571/200000$ (so $\sqrt{12 C_{1,3}} < 1.461$). For higher moments such as $b_{2,3}$ (with $p = 2, r = 4$), the conditional glueball term retains only the trivial positivity factor $1$, $\lvert b_{2,3}^{(G)}\rvert \le \sqrt{6\, a_{2,2}^{(0)}\, g_{2,0}^{(G)}} / M_G^2$ (the massless-limit factor $\sqrt{48581/50000}$ from Theorem 6.4 is excluded here, since it holds only in the idealized gapped $s + t + u = 0$ approximation). Hence $\lvert A''(0)\rvert \le 2 \mathcal{R}_{2,2}$ and $\lvert D''(0)\rvert \le \frac{2}{3}(\mathcal{R}_{2,2} + 2 \mathcal{R}_{0,2})$, where $\mathcal{R}_{J,2}$ denotes the right-hand side above. (Tightening the meson term via the isolated-$\rho$ table replaces $C_{1,3}/M^4$ by $46977/(10^6 m_\rho^4)$ when $M'^2/m_\rho^2 \ge 11/4$.)
3. **Total scalar radius $\langle r^2 \rangle_S = 6 b_{0,1}$ and $3 L_{11} + L_{12}$ (at $\Lambda = \infty$):**
$$
\frac{1}{6}\big\lvert \langle r^2 \rangle_S \big\rvert = \frac{4 \lvert 3 L_{11} + L_{12} \rvert}{f_\pi^2} \le \frac{\sqrt{6\, a_{0,1}^{(1),M}}}{\hat{f}_\pi} + \sqrt{3\, \Delta a_{0,0}^{(0)}\, g_{2,0}^{(G)}}.
$$
4. **Total tensor radius $\langle r^2 \rangle_A = 6 b_{2,1}$ ($L_{12}$) and mechanical radius ($4 L_{11} + L_{12}$):** Splitting $b_{2,1} = b_{2,1}^{(M)}(\Lambda) + b_{2,1}^{(G)}(\Lambda) + \delta b_{2,1}^{\mathrm{UV}}(\Lambda)$ on a finite FESR cutoff $\Lambda$ (with UV tail $\delta b_{2,1}^{\mathrm{UV}}(\Lambda) = \int_{\Lambda^2}^\infty \frac{\rho_2^{(T\pi\pi)}(x)}{x^2} dx$ and $a_{2,1}^{(1),M}(\Lambda) \le a_{2,1}^{(1),M}$), or splitting $b_{2,1} = b_{2,1}^{(M)} + b_{2,1}^{(G)}$ under $\alpha_{\mathbb{P}}(0) < 2 - \epsilon$,
$$
\frac{1}{6}\big\lvert \langle r^2 \rangle_A \big\rvert = \frac{2 \lvert L_{12} \rvert}{f_\pi^2} \le \frac{\sqrt{12\, a_{2,1}^{(1),M}}}{\hat{f}_\pi} + \mathcal{R}_{2,1}^{(G)}(\Lambda),
$$
where $\mathcal{R}_{2,1}^{(G)}(\Lambda) = \sqrt{6\, a_{2,0}^{(0)}(\Lambda)\, \mu_{2,2}^{(G)}(\Lambda)} + \lvert \delta b_{2,1}^{\mathrm{UV}}(\Lambda)\rvert$ (or, at $\Lambda = \infty$, the fractional-moment bound of Theorem 6.2(2)), and $\frac{2\lvert 4 L_{11} + L_{12}\rvert}{f_\pi^2} = \lvert D'(0)\rvert \le \frac{1}{3}(\lvert b_{2,1}\rvert + 2\lvert b_{0,1}\rvert)$.
5. **Global Ward-identity lower bound on spectral strength ($F_J(0) = 1$):** For any cutoff $\Lambda$ with tail $\delta F_J^{\mathrm{UV}}(\Lambda) = \int_{\Lambda^2}^\infty \frac{\rho_J^{(T\pi\pi)}(x)}{x} dx$, splitting $1 = b_{J,0}^{(M)}(\Lambda) + b_{J,0}^{(G)}(\Lambda) + \delta F_J^{\mathrm{UV}}(\Lambda)$ and pairing $m = 0$ ($p = -1$) on $\Pi_J$ with $q = 1$ (meson) and $m = 1$ ($p = -2$) with $q = 2$ (glueball) yields the conditional **lower** bound
$$
\sqrt{\frac{c_{J,M}^{-1}}{2 \hat{f}_\pi^2}\, a_{J,-1}^{(1),M}(\Lambda)} + \sqrt{c_{J,G}^{-1}\, a_{J,-2}^{(0)}(\Lambda)\, \mu_{J,2}^{(G)}(\Lambda)} \ge 1 - \big\lvert \delta F_J^{\mathrm{UV}}(\Lambda) \big\rvert,
$$
where $a_{J,-n}(\Lambda) = \int^{\Lambda^2} x^{n-1} \rho_J(x)\, dx$ ($n = 1, 2$) are directly counterterm-free FESRs. (In the meson sector alone, removing glueballs and assuming $\lvert \delta F_2^{\mathrm{UV}}(\Lambda)\rvert \le 1$ gives $\frac{6}{\hat{f}_\pi^2} a_{2,-1}^{(1),M}(\Lambda) \ge (1 - \lvert \delta F_2^{\mathrm{UV}}(\Lambda)\rvert)^2 / 2$, mirroring the finite-$\Lambda$ $F_V(0) = 1$ sum-rule mechanism of [1, Sec. 4.2.1, Eqs. (4.7)--(4.8)], unrefereed context only.)

---

## 7. Explicit Feasibility Witness, Negative Controls, and Veneziano Comparison

### 7.1 Idealized Multi-Sector Toy Feasibility Witness (`C14`) and Negative Controls (`C15`)

To check that the global sector-resolved constraint set of Section 5.4 is non-empty and internally consistent, check `C14` constructs an **idealized** cut-free, meson-shift-free multi-sector toy witness (in units $M = 1$; using infinite-spin-tower rational amplitudes $M_{\mathrm{wit}}$ and $M_{stu}$, not a physical QCD solution or a joint mixing optimization) satisfying the listed constraints simultaneously, including exact Ward identities $F_0(0) = F_2(0) = 1$ **and** exact superconvergence $\sum r = 0$ ($F_J(s) = O(s^{-2})$):
- **Meson sector ($M = 1$):** $M^{(1)}(s, u) = M_{\mathrm{wit}}(s, u) + \frac{1}{4}\!\left(\frac{s}{2 - s} + \frac{u}{2 - u}\right)$, combining the scalar-subtracted $su$-pole amplitude at $m^2 = 1$ with a $J = 0$ resonance at $m^2 = 2$. It obeys $M^{(1)}(0, 0) = 0$, $g_{1,0}^{(1)} = 1 - \ln 2 + \frac{1}{8}$, all 15 planar null constraints $X_{n,\ell} = Y_{n,k} = 0$ ($n = 2, \dots, 6$), and the joint bound $w_{0,2} + 5 w_{2,2} = \frac{1}{16} + 5(65\ln 2 - 45) < g_{1,0}^{(1)}$ strictly.
- **Idealized massless-pion glueball-pole toy sector ($s + t + u = 0$, $m_{G_0}^2 = 4$, excited towers at $m_{G,1}^2 = 25 > 4 m_{G_0}^2 = 16$ with exact rational velocity $\beta_1 = \sqrt{1 - 16/25} = \frac{3}{5}$, and $m_{G,2}^2 = 100$; no $2\pi$ cut or NLO meson shifts):**
$$
\mathcal{T}_{aaaa}^{(2)}(s, t, u) = 4\!\left(\frac{1}{4 - s} + \frac{1}{4 - t} + \frac{1}{4 - u}\right) + \frac{7}{16}\cdot 25^2 M_{stu}\!\left(\frac{s}{25}, \frac{t}{25}, \frac{u}{25}\right) + \frac{7}{16}\cdot 100^2 M_{stu}\!\left(\frac{s}{100}, \frac{t}{100}, \frac{u}{100}\right).
$$
It has a $0^{++}$ pole $G_0$ at $m_{G_0}^2 = 4$, exact $g_{2,0}^{(G)} = \frac{1}{16} + \frac{7}{32} + \frac{7}{32} = \frac{1}{2}$, satisfies the idealized massless STU null constraints $N_{4,1} = N_{5,1} = N_{6,1} = 0$ (since $N_{n,1}(0) = 0$ on the scalar exchange), and with $M_G = 2$ ($M_G^2 = 4$) obeys $M_G^4 \mu_{2,4}^{(G)} = M_G^{-4} w_{2,4}^{\mathrm{STU}} = \frac{119}{10000} c_2^{stu} < \frac{48581}{50000}\, g_{2,0}^{(G)} = \frac{48581}{100000}$ strictly (equivalently $w_{2,4}^{\mathrm{STU}} / \langle y^2 \rangle_{\mathrm{STU}} = \frac{119}{5000} c_2^{stu} < \frac{48581}{50000}$, consistent with the idealized massless-limit Theorem 6.4).
- **Shared form-factor residues, Ward identities, and exact superconvergence:**
  - For $J = 2$, taking $F_2(s) = \frac{2/3}{1 - s} + \frac{34/3}{25 - s} - \frac{12}{100 - s}$ satisfies both $F_2(0) = \frac{2}{3} + \frac{34}{75} - \frac{12}{100} = 1$ and exact superconvergence $\sum r_2 = \frac{2}{3} + \frac{34}{3} - 12 = 0$, with moments $b_{2,1} = \frac{1709}{2500}$ and $b_{2,2} = \frac{33369}{50000}$. Explicit spectral weights $f_{M,2}^2 = \frac{1}{2}$ ($m^2 = 1$), $f_{G,1}^{(2)2} = \frac{1}{10}$ ($m^2 = 25$), and $f_{G,2}^{(2)2} = \frac{1}{500}$ ($m^2 = 100$) strictly exceed the respective unitarity minima $r_{M,2}^2/(24 c_2^{su})$, $r_{G,1}^2/(6 \cdot \frac{7}{16} \cdot 25^3 c_2^{stu})$, and $r_{G,2}^2/(6 \cdot \frac{7}{16} \cdot 100^3 c_2^{stu})$.
  - For $J = 0$, taking $F_0(s) = \frac{1}{2 - s} + \frac{18/7}{4 - s} - \frac{25/7}{25 - s}$ satisfies both $F_0(0) = \frac{1}{2} + \frac{9}{14} - \frac{1}{7} = 1$ and exact superconvergence $\sum r_0 = 1 + \frac{18}{7} - \frac{25}{7} = 0$, with moments $b_{0,1} = \frac{81}{200}$ and $b_{0,2} = \frac{3299}{20000}$. Explicit spectral weights $f_{M,0}^2 = \frac{1}{4}$ ($m^2 = 2$), $f_{G,0}^2 = \frac{3}{5}$ ($m^2 = 4$), and $f_{G,1}^{(0)2} = \frac{1}{500}$ ($m^2 = 25$) strictly exceed the unitarity minima $\frac{1}{6}$, $\frac{27}{49}$, and $(25/7)^2/(3 \cdot \frac{7}{16} \cdot 25^3 c_0^{stu})$ (with $c_0^{stu} = \frac{2}{3}\ln 2$).
  - Every combined triangle inequality of Corollary 6.5 (for $b_{2,2}$, $b_{0,2}$, and $b_{0,1}$) holds strictly on these explicit spectral weights, and standalone sample saturated (rank-1) and strictly positive-definite (rank-3) $3 \times 3$ $(T, \pi\pi, G_0 G_0)$ matrices at $m_{G,1}^2 = 25$ with $\beta_1 = \frac{3}{5}$ (using independent rational couplings $(5, \frac{2}{3}, \frac{1}{2}\beta_1)$, without constructing a full massive $G_0 G_0$ amplitude) pass exact rational diagonal-pivoting PSD verification.

Check `C15` runs six negative controls confirming rejection of: (NC1) a unitarity-violating indefinite $2 \times 2$ matrix; (NC2) a pure $J = 2$ spectrum ($Y_{2,1}(2) = -6 \neq 0$); (NC3) a claimed planar bound $C = 177/1000$ below the $M_{su\text{-pole}}$ witness; (NC4) the spurious naive $J \le 40$ massless STU dual $(963/1000, 201/50000, 63/1250000)$ (rejected by both the cubic discriminant and explicit evaluation $< 0$ at $J = 6, t = 1$); (NC5) an unbalanced $J = 1$ plus $J = 3$ spectrum ($X_{3,1} = 16 \neq 0$); and (NC6) an un-pinched near-degenerate $F^{(0)}$ double-pole residue $-f_G g_M \kappa \neq 0$.

### 7.2 Explicit Comparison: Fixed-$N_f$ ('t Hooft) vs. Veneziano Limit

Throughout this work we remain strictly in the fixed-$N_f$ 't Hooft limit requested by the problem. For contrast only, holding $x_f \equiv N_f / N > 0$ fixed as $N \to \infty$ (the Veneziano limit) alters the hierarchy in every channel:

| Quantity | Fixed-$N_f$ ('t Hooft) limit | Veneziano limit ($x_f = N_f/N$ fixed) |
|---|---|---|
| $\Pi_J^{(TT)}$: glueball vs. meson | $G$: $O(N^2)$; $M^0$: $O(N N_f) = O(N)$ | **Both** $O(N^2)$ ($M^0$: $O(x_f N^2)$); $2\pi$ cut also $O(x_f^2 N^2)$ |
| $\mathcal{T}_{abcd}$: single- vs. double-trace | $M$: $O(N^{-1})$; $D$: $O(N^{-2})$ | $M$: $O(N^{-1})$; $D$: $O(N^{-2})$, but $T^{(\mathbf{1})} \supset d_\pi D = O(x_f^2 N^0)$ vs $\frac{d_\pi}{N_f} M = O(x_f N^0)$ |
| Meson--glueball mixing $\langle G \rvert \mathcal{L} \lvert M^0 \rangle$ | $O(\sqrt{N_f/N}) = O(N^{-1/2})$ | $O(\sqrt{x_f}) = O(1)$ (full $O(1)$ mixing everywhere) |
| Decay widths $\Gamma_M$, $\Gamma_G$ | $O(N_f/N) \to 0$, $O(d_\pi/N^2) \to 0$ | $\Gamma_M = O(x_f) = O(1)$, $\Gamma_G = O(x_f^2) = O(1)$ (not narrow) |
| $\langle 0 \rvert \bar{T}_q \lvert G \rangle$ / $\Pi_J^{(T_q)}$ | $O(N^0)$ / $O(N N_f)$ (glueball-free at LO) | $O(x_f N)$ / $O(x_f N^2)$ (glueballs and mesons at same order) |
| Bootstrap structure | Narrow-width meromorphic + 2-sector pinched weights | No meromorphicity, no $G/M$ separation; full coupled-channel finite-width KKP cut bootstrap with $\mathcal{M}_J(s) \succeq 0$ |

*(Note on $T^{(\mathbf{1})}$ in the Veneziano limit: $T^{(\mathbf{1})} = O(x_f N^0)$ means $\pi\pi$ singlet scattering is **not** weakly coupled in the flavor-singlet channel, whereas fixed-flavor $\mathcal{T}_{aaaa} = O(N^{-1})$ via $M$ and $O(N^{-2})$ via $D$ still obeys $O(N^{-1})$ scaling; likewise $\rho_J^{2\pi} \propto d_\pi \sim x_f^2 N^2$ puts the two-pion continuum at the same $O(N^2)$ order as $\Pi_J^{(TT)}$ and gives all resonances $O(1)$ widths, requiring the full finite-width bootstrap of Theorem 3.1 without a narrow-width pole expansion.)*

---

## 8. References

All 16 numbered references below were opened and verified directly, and every one is cited in the body prose above. References [1--3] are unrefereed 2026 preprints cited strictly for motivation and context and never used as premises; References [4--14, 16] are 12 refereed journal publications; and Reference [15] is a Les Houches lecture set used only for standard large-$N$ counting background. Crossref `filter=updates:` returned zero updates on all 12 journal DOIs (checked 2026-12-25); INSPIRE-HEP lists one erratum for Ref. [11] (Nucl. Phys. A **692** (2001) 647--648, DOI 10.1016/S0375-9474(01)01148-4, incorporated into arXiv:hep-ph/9908261v2), and Ref. [11] is cited only for the standard form-factor definition in Eqs. (5.1)--(5.2).

1. J. Albert, D. Kosva, and L. Rastelli, *Bootstrapping Pion Form Factors at Large N*, arXiv:2606.19420v1 (2026; unrefereed, not used as a premise; Sec. 2.2 Eq. (2.16), Sec. 3.2 Eqs. (3.10)--(3.11), Sec. 4.2.1 Eqs. (4.7)--(4.8), Sec. 5, p. 35), https://arxiv.org/abs/2606.19420
2. S. Bocchia and A. Guerrieri, *Large N hadron scattering bootstrap: massive pions and glueballs*, arXiv:2610.31578v1 (2026; unrefereed, not used as a premise; Secs. 5.1--5.2, Eqs. (5.1), (5.7), pp. 26--28, App. F), https://arxiv.org/abs/2610.31578
3. R. Cordoba, Y. He, M. Kruczenski, D. Ping, J. Mohanty, and E. Alegria, *Gauge Theory Bootstrap with varying $N_c$*, arXiv:2611.16824v1 (2026; unrefereed, not used as a premise; Sec. 3, p. 10, Eq. (3.33), App. B Eq. (B.1), App. C Eqs. (C.22)--(C.23); note v1 contains no Section 3.3), https://arxiv.org/abs/2611.16824
4. J. Albert and L. Rastelli, *Bootstrapping pions at large N*, JHEP **08** (2022) 151, DOI 10.1007/JHEP08(2022)151, arXiv:2203.11950 (Eqs. (2.1), (2.11a), (2.14), (3.11), (3.16), (6.2b)), https://arxiv.org/abs/2203.11950
5. D. Karateev, S. Kuhn, and J. Penedones, *Bootstrapping massive quantum field theories*, JHEP **07** (2020) 035, DOI 10.1007/JHEP07(2020)035, arXiv:1912.08940 (Eq. (3.17)), https://arxiv.org/abs/1912.08940
6. D. Karateev, *Two-point functions and bootstrap applications in quantum field theories*, JHEP **02** (2022) 186, DOI 10.1007/JHEP02(2022)186, arXiv:2012.08538 (Eqs. (6.36), (6.41)), https://arxiv.org/abs/2012.08538
7. Y. Hatta, A. Rajan, and K. Tanaka, *Quark and gluon contributions to the QCD trace anomaly*, JHEP **12** (2018) 008, DOI 10.1007/JHEP12(2018)008, arXiv:1810.05116 (Eqs. (3.9), (4.35)), https://arxiv.org/abs/1810.05116
8. M. F. Zoller and K. G. Chetyrkin, *OPE of the energy-momentum tensor correlator in massless QCD*, JHEP **12** (2012) 119, DOI 10.1007/JHEP12(2012)119, arXiv:1209.1516v3 (Eqs. (1.13), (3.4)--(3.5), (4.1)--(4.2)), https://arxiv.org/abs/1209.1516
9. X.-B. Tong, J.-P. Ma, and F. Yuan, *Gluon gravitational form factors at large momentum transfer*, Phys. Lett. B **823** (2021) 136751, DOI 10.1016/j.physletb.2021.136751, arXiv:2101.02395 (Eqs. (5)--(6)), https://arxiv.org/abs/2101.02395
10. X.-B. Tong, J.-P. Ma, and F. Yuan, *Perturbative calculations of gravitational form factors at large momentum transfer*, JHEP **10** (2022) 046, DOI 10.1007/JHEP10(2022)046, arXiv:2203.13493 (Eq. (5.6)), https://arxiv.org/abs/2203.13493
11. B. Kubis and U.-G. Meissner, *Virtual photons in the pion form factors and the energy-momentum tensor*, Nucl. Phys. A **671** (2000) 332--356, DOI 10.1016/S0375-9474(99)00823-4 [Erratum: Nucl. Phys. A **692** (2001) 647--648, DOI 10.1016/S0375-9474(01)01148-4], arXiv:hep-ph/9908261v2 (Eqs. (5.1)--(5.2)), https://arxiv.org/abs/hep-ph/9908261
12. K. Tanaka, *Operator relations for gravitational form factors of a spin-0 hadron*, Phys. Rev. D **98** (2018) 034009, DOI 10.1103/PhysRevD.98.034009, arXiv:1806.10591v3 (Eqs. (6), (9); note convention $\frac{1}{2}\Theta_2 = 2 A$, i.e. $P = (p+p')/2$), https://arxiv.org/abs/1806.10591
13. W. Broniowski and E. Ruiz Arriola, *Gravitational form factors of the pion and meson dominance*, Phys. Lett. B **859** (2024) 139138, DOI 10.1016/j.physletb.2024.139138, arXiv:2405.07815 (Eqs. (1), (6), (8), (23), (28)--(29)), https://arxiv.org/abs/2405.07815
14. S. Caron-Huot and V. Van Duong, *Extremal effective field theories*, JHEP **05** (2021) 280, DOI 10.1007/JHEP05(2021)280, arXiv:2011.02957 (Eqs. (2.23), (3.29), Sec. 3.4), https://arxiv.org/abs/2011.02957
15. A. V. Manohar, *Large N QCD*, in *Probing the Standard Model of Particle Interactions*, eds. F. David and R. Gupta, Les Houches Lectures (1997, pp. 1091--1169; lecture notes, background only; Sec. 3.3), arXiv:hep-ph/9802419v1, https://arxiv.org/abs/hep-ph/9802419
16. J. Albert, J. Henriksson, L. Rastelli, and A. Vichi, *Bootstrapping mesons at large N: Regge trajectory from spin-two maximization*, JHEP **09** (2024) 172, DOI 10.1007/JHEP09(2024)172, arXiv:2312.15013 (Sec. 4.1, Eq. (4.1)), https://arxiv.org/abs/2312.15013

*Unopened pre-arXiv classics (excluded from the opened-source list above and from `Sources used:` in `issue_draft.md`; referenced only as standard background in Sections 2.2 and 4.1 via [11, 13, 15], with the $L_{11}, L_{12}$ matching re-derived directly in Section 2.2):* G. 't Hooft, *A Planar Diagram Theory for Strong Interactions*, Nucl. Phys. B **72** (1974) 461, DOI 10.1016/0550-3213(74)90154-0; E. Witten, *Baryons in the 1/n Expansion*, Nucl. Phys. B **160** (1979) 57--115, DOI 10.1016/0550-3213(79)90232-3; and J. F. Donoghue and H. Leutwyler, *Energy and momentum in chiral theories*, Z. Phys. C **52** (1991) 343--351, DOI 10.1007/BF01560453.
