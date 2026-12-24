# PC-12989: A Spin-2 Mass Gap in Asymptotically Minkowski String Vacua

## 0. Summary of Results, Claim Scope, and Open Questions

**Problem (PC-12989).** Can a consistent string-theory vacuum realize four-dimensional massive gravity with asymptotically Minkowski external spacetime---specifically, an explicit background with a dynamical four-dimensional graviton coupling to four-dimensional sources and a strictly positive lower edge $m_g > 0$ of the physical four-dimensional spin-2 mass spectrum (including all extra-dimensional tensor modes and any continuous spectrum)---or is there a no-go theorem forbidding such a realization? See `[EJP22]` (Sec. 1), `[BL18]` (Sec. 7), and `[DDMT23]` (Secs. 1, 3.3--3.4, 4).

**Claim classification: partial result.** We do **not** claim an unconditional no-go theorem covering all nonperturbative string vacua, nor an isolated four-dimensional massive graviton with finite $M_{\mathrm{Pl},4}$. Instead, addressing the entry point in the problem statement---whether AdS spin-2 localization mechanisms extend to Minkowski backgrounds with infinite warped volume, alongside perturbative worldsheet CFTs---we prove four rigorous, self-contained theorems (with sharp counterexamples separating every hypothesis) that sharply constrain both the existence of a positive spin-2 gap $m_g > 0$ and the possibility of an isolated massive graviton $0 < m_0 \ll m_1$:

1. **Theorem 1 (Exterior-REC essential-spectrum no-go and linear-warp threshold, arbitrary $d \ge 3$, $n \ge 1$).** On any two-derivative warped Minkowski background $\mathbb{R}^{1,d-1} \times_w X_n$ with infinite warped volume satisfying the Reduced Energy Condition (REC; shown in Lemma 1 to coincide at $\Lambda_d = 0$ with the transverse-null Null Energy Condition) *only outside* an arbitrary compact core $K \subset X_n$---which may contain arbitrary orientifold planes, singular sources, localized quantum corrections, and arbitrary nonnegative compactly supported induced $d$-dimensional Einstein--Hilbert (DGP-type) kinetic measures---if the exterior is complete in the physical Einstein-frame metric $\hat g$ and the warp factor obeys $e^{A(y)} = o(d_{\hat g}(y, \Sigma))$, then the exterior is automatically optically complete and **every** self-adjoint extension $T$ of the Bachas--Estes spin-2 operator has $0 \in \sigma_{\mathrm{ess}}(T)$ (hence $m_g = 0$ for every nonnegative extension). More generally, if $\lambda_* := \max\{0, \limsup_{d_{\hat g}(y,\Sigma) \to \infty} e^{A(y)} / d_{\hat g}(y,\Sigma)\} < \infty$, then $\sigma_{\mathrm{ess}}(T) \cap [0, C_{d,n}^2 \lambda_*^2] \neq \emptyset$ with $C_{d,n} = d + n - 2$ ($n \ge 2$) and $C_{d,1} = (d-1)/2$. In ten-dimensional string frame with $A_s \le A_{s,\max}$ on a $\hat g_s$-complete exterior, $m_g > 0$ requires exponentially decaying string coupling $g_s$ in optical distance. Unlike `[DDMT23]` (Prop. 4.1) and `[DDMT25]` (Eq. (4.6)), this uses the $1$-Bakry--Emery lift $\operatorname{Ric}_f^1 \ge \operatorname{Ric}_f^{2-d} \ge 0$ (`[WY16]`) and needs **no** bound on $\lvert \nabla A \rvert$, **no** lower bound on $A$, and **no** global exclusion of O-planes. The accompanying finite-measure tail bound in Lemma 2 also rigorously confirms the IR continuum edges of near-horizon $\mathrm{D}p$-branes ($p \le 5$) discussed heuristically in `[DDMT23]` (Sec. 4.1).

2. **Theorem 2 (No isolated massive graviton in cohomogeneity-1 / factorized-density warped Minkowski vacua, arbitrary $d \ge 3$, $n \ge 1$).** Escaping Theorem 1 requires either linear-dilaton growth ($\lambda_* > 0$) or optical incompleteness with superlinear $e^A$ (an AdS-like UV boundary). For any warped Minkowski solution on $(a,b) \times Y_{n-1}$ (or $(a,b)$ for $n=1$) with optical metric $g = \mathrm{d}t^2 + g_{ij}(t,\theta)\,\mathrm{d}\theta^i\mathrm{d}\theta^j$, $A = A(t)$, factorized fiber density $\sqrt{\det g_{ij}(t,\theta)} = v(t)\rho(\theta)$, directional REC $\tilde T_{tt} \ge 0$ on piecewise-$C^2$ segments, and arbitrary locally finite interior smeared **positive-tension** $p$-branes ($p \ge d-1$), while permitting arbitrary tension (even negative) or smooth shrinking-sphere caps at finite endpoints, the function $U(t) := \mu(t)^{-1/(d-1)}$ ($\mu = e^{(D-2)A} v$) is globally convex on $(a,b)$. Via Darboux factorization $Q^* Q \leftrightarrow Q Q^*$, a complete endpoint-core proof showing $C_c^\infty(a,b)$ is a core for $Q^*$, and a self-contained Prufer-angle comparison, the spin-2 min-max masses satisfy
   $$m_k(\Delta_f) \le (k+1)\, m_0(\Delta_f) \qquad \text{for all } k \ge 1$$
   whenever $m(X_n) = \infty$ (in particular $m_1 \le 2 m_0$, excluding parametric separation $0 < m_0 \ll m_1$ and turning the heuristic remark of `[BL18]` Sec. 7 into a sharp inequality; note the $O(1)$ realization of the strong spin-2 conjecture of `[KLP18]` Eq. (22)). When $m(X_n) < \infty$, $m_0 = 0$ and the radial sector satisfies $m_k(L_0) \le k\, m_1(L_0)$ for all $k \ge 2$. Six explicit analytic examples prove sharpness of every hypothesis: (i) the $d=3$ $\mathrm{AdS}_4$ hard wall achieves exact equality $m_k = (k+1) m_0$; (ii) an asymmetric two-brane $\mathrm{AdS}_5$ slice with a single interior negative-tension brane ($\kappa_5^2 \tau_1 = -6$, inspired by `[GRS00]`) achieves $m_1/m_0 \ge \pi \sqrt{(3M^2-2)/24} \to \infty$ (already $> 2$ for $M \ge 2$); (iii) an artificial Dirichlet wall on $\mathrm{AdS}_5$ achieves $m_1/m_0 > (\pi/4)(1+L) \to \infty$; (iv) a 5D linear-dilaton half-line with an induced DGP kinetic term ($\gamma > 1/Q$) achieves $m_1/m_0 = Q\gamma / \sqrt{2Q\gamma - 1} \to \infty$; (v) $\mathrm{AdS}_4$ Karch--Randall slicing ($\Lambda_4 < 0$) violates convexity ($U = \sin t$, $U'' = -U$); and (vi) Witten's smooth 11D $\mathrm{AdS}_7$ soliton $\times S^4$ (`[Wit98]` Eq. (4.6)) has a purely discrete gapped spectrum with certified enclosure $4.2291 < m_0 < 4.7648$ and $m_1 < 9.5295$ (in unit soliton radius), illustrating $m_0 > 0$ with $m_1 \le 2 m_0$ and an $\mathrm{AdS}_7 \times S^4$ UV boundary.

3. **Theorem 3 (Sharp non-symmetric Hersch--Yamabe bound for conformal/brane-type transverse $\mathbb{R}^k$, $k \ge 3$).** Removing both cohomogeneity-1 symmetry and REC/superharmonicity, let $D \subseteq \mathbb{R}^k$ ($k \ge 3$) be nonempty and open and let $\nu$ be any nonzero nonnegative Radon measure on $D$ (covering Type II $\mathrm{D}3$--$\mathrm{D}6$, $\mathrm{NS}5$, 11D $\mathrm{M}5$, intersecting $1/4$-BPS $\mathrm{D}4$--$\mathrm{NS}5$, and arbitrary localized DGP-type kinetic measures; reducing to $-\Delta_D u = m^2 u\,\mathrm{d}\nu$ on fiber-constant modes). If $m_0 > 0$ on $\dot H_0^1(D)$---which automatically equals the maximal/Cheeger domain when $D = \mathbb{R}^k$ and $\nu(\mathbb{R}^k) = \infty$---then
   $$\frac{m_1}{m_0} \le \sqrt{\frac{k+2}{k-2}},$$
   yielding $\sqrt{2}$ for $k=6$ ($\mathrm{D}3$), $\sqrt{7/3}$ for $k=5$ ($\mathrm{D}4$/$\mathrm{M}5$), $\sqrt{3}$ for $k=4$ ($\mathrm{D}5$/$\mathrm{NS}5$), and $\sqrt{5}$ for $k=3$ ($\mathrm{D}6$/$\mathrm{D}4$--$\mathrm{NS}5$). Equality is attained by $W(x) = 4(1 + \lvert x \rvert^2)^{-2}$, which at $k = 6$ is globally superharmonic ($-\Delta_{\mathbb{R}^6} W = 96(1+\lvert x \rvert^2)^{-4} > 0$, zero O3-planes) with infinite warped volume and asymptotically $\mathrm{AdS}_5 \times S^5$ UV geometry.

4. **Theorem 4 (Perturbative closed-string worldsheet CFT dichotomy and exact $\mathrm{SL}(2,\mathbb{R})_k/\mathrm{U}(1)$ cigar / double-scaled LST spectrum).** For any factorized critical Type IIA/IIB background $\mathbb{R}^{1,3} \times \mathcal{C}_{\mathrm{int}}$ with unitary $\mathcal{N}=1$ internal SCFT $\mathcal{C}_{\mathrm{int}}$ ($c_{\mathrm{int}} = \bar c_{\mathrm{int}} = 9$): (a) if $\mathcal{C}_{\mathrm{int}}$ admits a normalizable $\mathrm{SL}(2,\mathbb{C})$ vacuum $\lvert 0 \rangle_{\mathrm{int}}$ surviving the GSO projection, then a normalizable massless 4D graviton exists ($m_g = 0$); (b) if instead the physical NS and $\overline{\mathrm{NS}}$ spectra of $\mathcal{C}_{\mathrm{int}}$ have strictly positive gaps $h_0, \bar h_0 > 0$, then every physical 4D spin-2 state (across NS--NS, R--R, NS--R, and R--NS) obeys $M^2 \ge (4/\alpha') \min\{\max(h_0, \bar h_0), 1\}$; (c) in the exact supersymmetric Type IIA/IIB double-scaled little string theory (DS-LST) background $\mathbb{R}^{1,3} \times T^2 \times (\mathrm{SL}(2,\mathbb{R})_k/\mathrm{U}(1) \times \mathrm{SU}(2)_k/\mathrm{U}(1))/\mathbb{Z}_k$ (`[GK99]`, `[IKPT04]`, $k \in \mathbb{Z}_{\ge 2}$), which is smooth and arbitrarily weakly coupled ($g_s(\rho) = g_0/\cosh\rho \le g_0$, $g_s \to 0$ down the throat), the GSO-surviving NS--NS continuum begins at exact spin-2 threshold $m_g^2 = 1/(k\alpha') > 0$ (matching the cigar supergravity operator), while every NS discrete-representation state in the extended $\mathcal{N}=2$ character decomposition (`[IKPT04]` Eqs. (3.14), (3.39), (4.29)) satisfies $h_{\mathrm{cigar}} \ge 1/(2k) > 1/(4k)$, so **no** isolated discrete massive spin-2 mode sits below the continuum edge. Explicitly, this realizes a strictly positive spin-2 continuum edge on exact $\mathbb{R}^{1,3}$ at weak coupling, **not** dynamical 4D massive gravity in asymptotically 10D Minkowski space: $M_{\mathrm{Pl},4} = \infty$, the bulk is asymptotically linear dilaton, and the dual is a decoupled non-gravitational 4D/6D little string theory (`[GK99]` Sec. 3).

**What remains open.** Four regimes are not settled by Theorems 1--4: (1) genuinely nonperturbative or strongly coupled string vacua without a two-derivative supergravity or factorized worldsheet CFT description; (2) warped backgrounds with non-compactly supported higher-derivative/$\alpha'$ corrections (such as unlocalized $R^4$ modifications of the spin-2 operator); (3) non-cohomogeneity-1, non-conformally-flat, **optically incomplete** warped $\mathbb{R}^{1,3} \times_w X_6$ solutions (e.g. generic non-symmetric warped $\mathrm{CY}_3$ with AdS-like UV boundary) or two-derivative solutions containing **non-compact** O-plane loci reaching infinity; and (4) non-factorized worldsheet CFTs (including nontrivial RR backgrounds or twisted/asymmetric/S-fold constructions).

**Notation and verification companion.** Every symbolic identity, exact rational inequality, brane exponent, discrete-character minimum, and certified real-ball enclosure is independently verified offline by the companion script `verify.py` (247 checks, 0 failures; using Python stdlib `fractions`, SymPy, and `python-flint` `arb`, with 0 `assert` statements and exact `type(cond) is bool` enforcement).

---

## 1. Setup, Conventions, and the REC--NEC Identity

Consider a $D$-dimensional Lorentzian spacetime ($D = d + n$, $d \ge 3$, $n \ge 1$; physically $d = 4$, $D = 10$ or $11$) of warped-product form with $d$-dimensional Minkowski external slices $\mathbb{R}^{1,d-1}$ (mostly-plus signature $\eta = \operatorname{diag}(-1, +1, \dots, +1)$):
$$
\mathrm{d}s_D^2 = \tilde G_{MN}\,\mathrm{d}X^M \mathrm{d}X^N = e^{2A(y)}\,\eta_{\mu\nu}\,\mathrm{d}x^\mu \mathrm{d}x^\nu + \hat g_{mn}(y)\,\mathrm{d}y^m \mathrm{d}y^n = e^{2A(y)}\bigl(\eta_{\mu\nu}\,\mathrm{d}x^\mu \mathrm{d}x^\nu + g_{mn}(y)\,\mathrm{d}y^m \mathrm{d}y^n\bigr),
\tag{1.1}
$$
where $y \in X_n$ (a connected $n$-manifold, possibly with boundary or singular loci), $\hat g$ is the physical Einstein-frame internal metric, $A : X_n \to \mathbb{R}$ is the warp factor, and
$$
g_{mn} := e^{-2A}\,\hat g_{mn}
\tag{1.2}
$$
is the **optical** (conformal) internal metric. Define the scalar weight function and weighted Riemannian measure
$$
f := (D - 2)A, \qquad \mathrm{d}m := e^{f}\,\mathrm{dvol}_g = e^{(D-2)A}\,\mathrm{dvol}_g = e^{(d-2)A}\,\mathrm{dvol}_{\hat g}.
\tag{1.3}
$$
The effective $d$-dimensional Planck scale satisfies $M_{\mathrm{Pl},d}^{d-2} = \kappa_D^{-2} m(X_n)$, where $\kappa_D^2 = 8\pi G_D$ enters the $D$-dimensional Einstein-frame action $S = (2\kappa_D^2)^{-1} \int \sqrt{-\tilde G}\,R(\tilde G)\,\mathrm{d}^D X + S_{\mathrm{matter}}$ with field equations
$$
R_{MN}(\tilde G) - \tfrac{1}{2} R(\tilde G)\,\tilde G_{MN} = \kappa_D^2 T_{MN}, \qquad T_{MN} := -\frac{2}{\sqrt{-\tilde G}}\frac{\delta S_{\mathrm{matter}}}{\delta \tilde G^{MN}}.
\tag{1.4}
$$
By $d$-dimensional Poincare invariance, $T_{\mu\nu} = \frac{1}{d} T_{\mathrm{ext}}\,\tilde G_{\mu\nu}$ where $T_{\mathrm{ext}} := \tilde G^{\mu\nu} T_{\mu\nu} = -d\,e^{-2A} T_{00}$, and $T_{\mu m} = 0$.

For linearized transverse-traceless four-dimensional (or $d$-dimensional) metric perturbations $\delta \tilde G_{\mu\nu}(x,y) = e^{2A(y)} h_{\mu\nu}^{[\mathrm{tt}]}(x)\,\psi(y)$, $\delta \tilde G_{\mu m} = \delta \tilde G_{mn} = 0$, with $\partial^\mu h_{\mu\nu}^{[\mathrm{tt}]} = 0$, $\eta^{\mu\nu} h_{\mu\nu}^{[\mathrm{tt}]} = 0$, and $\Box_\eta h_{\mu\nu}^{[\mathrm{tt}]} = m^2 h_{\mu\nu}^{[\mathrm{tt}]}$, the linearized two-derivative equations of motion decouple universally (`[BE11]` Eqs. (2.19)--(2.20), `[DT21]` Sec. 2, `[DDMT23]` Eqs. (1.1)--(1.2)) into the scalar eigenvalue equation for the nonnegative weighted Laplacian
$$
\Delta_f \psi := -e^{-f}\operatorname{div}_g\bigl(e^{f}\nabla_g \psi\bigr) = -e^{-(d-2)A}\operatorname{div}_{\hat g}\bigl(e^{dA}\nabla_{\hat g}\psi\bigr) = m^2 \psi,
\tag{1.5}
$$
symmetric on $L^2(X_n, m)$ with Dirichlet energy $\mathcal{E}(\psi) := \int_{X_n} \lvert \nabla_g \psi \rvert_g^2\,\mathrm{d}m$. If in addition a nonnegative induced $d$-dimensional Einstein--Hilbert term $\frac{1}{2\kappa_D^2}\int \mathrm{d}^d x\,\mathrm{d}\nu_0(y)\,\sqrt{-g^{(d)}}\,R^{(d)}$ (as in `[DGP00]` Eq. (1) or localized $R^4$ terms as in `[AMV02]` Sec. 1--2, with $g^{(d)}_{\mu\nu} = e^{2A}(\eta_{\mu\nu} + h_{\mu\nu}^{[\mathrm{tt}]})$ so $\sqrt{-g^{(d)}}\,R^{(d)} = e^{(d-2)A}\sqrt{-\eta}\,R(\eta + h^{[\mathrm{tt}]})$) is added, absorbing the positive warp factor into $\mathrm{d}\nu_{\mathrm{ind}} := e^{(d-2)A}\,\mathrm{d}\nu_0$ (which preserves nonnegativity and support) shifts the $L^2$ measure to $\mathrm{d}\tilde m = \mathrm{d}m + \mathrm{d}\nu_{\mathrm{ind}}$ while leaving the $y$-gradient energy $\mathcal{E}(\psi)$ unchanged.

When $m(X_n) < \infty$ (finite $M_{\mathrm{Pl},d}^{d-2}$), the constant function $\psi \equiv 1$ lies in $L^2(X_n, m)$ with $\mathcal{E}(1) = 0$, giving a normalizable massless graviton $m_0 = 0$ in the Cheeger/Dirichlet-form extension (the settled case summarized in `[DDMT23]` Secs. 1 and 3.3). Throughout, for any nonnegative self-adjoint operator $T$ with quadratic form $q_T$ and form domain $\operatorname{dom}(q_T)$ on an infinite-dimensional Hilbert space, we denote its $0$-indexed Rayleigh--Ritz min-max values by
$$
\mu_k(T) := \inf_{\substack{V \subset \operatorname{dom}(q_T) \\ \dim V = k+1}}\;\sup_{u \in V \setminus \{0\}} \frac{q_T(u)}{\lVert u \rVert^2} \qquad (k = 0, 1, 2, \dots),
\tag{1.6}
$$
and write $m_k(T) := \mu_k(T)^{1/2}$. By the min-max principle, $0 \le \mu_0(T) \le \mu_1(T) \le \cdots \le \inf \sigma_{\mathrm{ess}}(T)$, and each $\mu_k(T)$ strictly below $\inf \sigma_{\mathrm{ess}}(T)$ is the $k$-th eigenvalue of $T$ counted with multiplicity (while $\mu_k(T) = \inf \sigma_{\mathrm{ess}}(T)$ once $k$ reaches or exceeds the total multiplicity of discrete eigenvalues below $\inf \sigma_{\mathrm{ess}}(T)$). In particular, $m_0(T) = (\inf \sigma(T))^{1/2} = m_g$.

**Sign convention for $N$-Bakry--Emery Ricci curvature.** For an $n$-dimensional weighted Riemannian manifold $(M, g, e^{f}\,\mathrm{dvol}_g)$ with $f \in C^2(M)$ and $N \in (-\infty, \infty] \setminus \{n\}$, define
$$
\operatorname{Ric}_f^N(g) := \operatorname{Ric}(g) - \operatorname{Hess}_g f - \frac{1}{N - n}\,\mathrm{d}f \otimes \mathrm{d}f.
\tag{1.7}
$$
*(Caution on conventions: Wylie and Yeroshkin `[WY16]` write the density as $e^{-f_{\mathrm{WY}}}\,\mathrm{dvol}_g$, so $f_{\mathrm{WY}} = -f$ and $-\operatorname{Hess}_g f = +\operatorname{Hess}_g f_{\mathrm{WY}}$.)*

**Lemma 1 (REC equals transverse-null NEC; free lift to $\operatorname{Ric}_f^1$).**
*On any open subset of $X_n$ where $g$ and $A$ are $C^2$ and the Einstein equations $(1.4)$ hold for $(1.1)$:*
1. *For every internal tangent vector $v \in T_y X_n$ with $\lvert v \rvert_g = 1$, define the $\tilde G$-null vector $k_v := (1, 0, \dots, 0, v) \in T_{(x,y)}(\mathbb{R}^{1,d-1} \times X_n)$ (so $\tilde G(k_v, k_v) = -e^{2A} + e^{2A} = 0$). Then*
   $$
   \operatorname{Ric}_f^{2-d}(g)(v, v) = \bigl(\operatorname{Ric}(g) - (D-2)\operatorname{Hess}_g A + (D-2)\,\mathrm{d}A \otimes \mathrm{d}A\bigr)(v, v) = \kappa_D^2 \Bigl(T_{mn} - \frac{1}{d} T_{\mathrm{ext}}\,\hat g_{mn}\Bigr) v^m v^n = \kappa_D^2\, T_{MN} k_v^M k_v^N.
   \tag{1.8}
   $$
   *In particular, the Reduced Energy Condition (REC) of `[DT21]` (Eqs. (2.18)--(2.19)), $T_{mn} - \frac{1}{d} T_{\mathrm{ext}}\,\hat g_{mn} \ge 0$, holds at $\Lambda_d = 0$ if and only if $T_{MN} k_v^M k_v^N \ge 0$ for all such null vectors $k_v$ (equivalently, $\operatorname{Ric}_f^{2-d}(g) \ge 0$). If instead $\eta_{\mu\nu}$ is replaced by an Einstein metric $\bar g_{\mu\nu}$ with $R_{\mu\nu}(\bar g) = \Lambda_d \bar g_{\mu\nu}$, then $\operatorname{Ric}_f^{2-d}(g) = \Lambda_d g + \kappa_D^2(T_{mn} - \frac{1}{d} T_{\mathrm{ext}} \hat g_{mn})$.*
2. *Every canonical two-derivative scalar field (with arbitrary potential $V$, cosmological constant, or Romans mass $F_0$), every magnetic or electric $p$-form field strength with positive kinetic term, and every positive-tension spacetime-filling $p$-brane ($p \ge d-1$) satisfies $\operatorname{Ric}_f^{2-d}(g) \ge 0$ at $\Lambda_d = 0$.*
3. *For every $n \ge 2$ and $d \ge 3$,*
   $$
   \operatorname{Ric}_f^1(g) - \operatorname{Ric}_f^{2-d}(g) = \frac{d-1}{(n-1)(D-2)}\,\mathrm{d}f \otimes \mathrm{d}f \ge 0.
   \tag{1.9}
   $$
   *Hence REC at $\Lambda_d = 0$ implies $\operatorname{Ric}_f^1(g) \ge 0$ with no bound on $\lvert \mathrm{d}A \rvert_g$.*

*Proof.*
(1) Writing $\tilde G = e^{2A} G_0$ with $G_0 = \bar g \oplus g$, the standard $D$-dimensional conformal Ricci transformation (using $\partial_\mu A = 0$) gives
$$
R_{\mu\nu}(\tilde G) = \Lambda_d \bar g_{\mu\nu} - \bar g_{\mu\nu}\bigl(\Delta_g^{\mathrm{geom}} A + (D-2)\lvert \nabla_g A \rvert_g^2\bigr),
$$
$$
R_{mn}(\tilde G) = R_{mn}(g) - (D-2)(\nabla_m \nabla_n A - \nabla_m A \nabla_n A) - g_{mn}\bigl(\Delta_g^{\mathrm{geom}} A + (D-2)\lvert \nabla_g A \rvert_g^2\bigr),
$$
where $\Delta_g^{\mathrm{geom}} A := \operatorname{div}_g(\nabla_g A)$ and $\nabla$ denotes the Levi-Civita connection of $g$ (cf. `[MN00]` Eq. (32)). Taking the external trace $\tilde G^{\mu\nu} R_{\mu\nu}(\tilde G) = d\,e^{-2A}(\Lambda_d - \Delta_g^{\mathrm{geom}} A - (D-2)\lvert \nabla_g A \rvert_g^2)$ and forming $R_{mn}(\tilde G) - \frac{1}{d}(\tilde G^{\mu\nu} R_{\mu\nu}(\tilde G))\tilde G_{mn}$ (with $\tilde G_{mn} = e^{2A} g_{mn}$) yields
$$
R_{mn}(g) - (D-2)\nabla_m \nabla_n A + (D-2)\nabla_m A \nabla_n A - \Lambda_d g_{mn}.
$$
Substituting $f = (D-2)A$ and $N = 2 - d$ into $(1.7)$ gives $-1/(N - n) = +1/(d + n - 2) = +1/(D-2)$, so $-\frac{1}{N-n}\mathrm{d}f \otimes \mathrm{d}f = +(D-2)\,\mathrm{d}A \otimes \mathrm{d}A$, matching the first two expressions in $(1.8)$. On the other hand, trace-reversing $(1.4)$ gives $R_{MN}(\tilde G) = \kappa_D^2(T_{MN} - \frac{1}{D-2} T \tilde G_{MN})$ with $T = \tilde G^{PQ} T_{PQ}$, so the total trace $T$ cancels identically in $R_{mn}(\tilde G) - \frac{1}{d}(\tilde G^{\mu\nu} R_{\mu\nu}(\tilde G))\tilde G_{mn} = \kappa_D^2(T_{mn} - \frac{1}{d} T_{\mathrm{ext}} \hat g_{mn})$. At $\Lambda_d = 0$, $T_{\mathrm{ext}} = -d\,e^{-2A} T_{00}$ and $\hat g_{mn} v^m v^n = e^{2A}$, so $(T_{mn} - \frac{1}{d} T_{\mathrm{ext}} \hat g_{mn}) v^m v^n = T_{mn} v^m v^n + T_{00} = T_{MN} k_v^M k_v^N$.

(2) Since $\tilde G(k_v, k_v) = 0$, any contribution to $T_{MN}$ proportional to $\tilde G_{MN}$ (scalar potentials, $\Lambda_D$, Romans mass $F_0$) drops out. Scalars with positive-definite target metric $G_{IJ}$ give $G_{IJ}(v^m \partial_m \phi^I)(v^n \partial_n \phi^J) \ge 0$. A magnetic $p$-form flux (purely internal) gives $\frac{1}{(p-1)!} \lvert \iota_v F_p \rvert_{\hat g}^2 \ge 0$; an electric $p$-form flux $F_p = e^{dA}\,\mathrm{d}x^0 \wedge \cdots \wedge \mathrm{d}x^{d-1} \wedge G_{p-d}$ ($p \ge d$) has $p - 1$ contracted inverse-metric factors $\tilde G^{AB} = e^{-2A} G_0^{AB}$ against two factors of $e^{dA}$ and therefore yields $e^{2(d+1-p)A}\bigl(\frac{1}{(p-d)!}\lvert G_{p-d} \rvert_g^2 - \frac{1}{(p-d-1)!}\lvert \iota_v G_{p-d} \rvert_g^2\bigr) = \frac{1}{(p-d)!} e^{2(d+1-p)A} \lvert G_{p-d}^\perp \rvert_g^2 \ge 0$ (since $\lvert v \rvert_g = 1$, with the $\iota_v$ term absent when $p = d$). A spacetime-filling $p$-brane ($p \ge d-1$) of tension $\tau_p \ge 0$ wrapping $\mathbb{R}^{1,d-1}$ and an internal $(p-d+1)$-plane with $g$-orthogonal projector $P_\parallel$ gives $T_{MN} = -\tau_p P_{MN}^{\parallel, \mathrm{tot}} \delta_\perp$, so $T_{00} + T_{mn} v^m v^n = \tau_p e^{2A}(1 - \lvert P_\parallel v \rvert_g^2)\delta_\perp \ge 0$ (see also `[DT21]` Sec. 2.4).

(3) Direct subtraction in $(1.7)$ gives $-\frac{1}{1-n} - \bigl(-\frac{1}{2-d-n}\bigr) = \frac{1}{n-1} - \frac{1}{D-2} = \frac{d-1}{(n-1)(D-2)} > 0$ for all $d \ge 3$ and $n \ge 2$. $\square$

*(Verified in `verify.py`, Section 1: explicit 5D Christoffel--Ricci tensor, trace cancellation, electric flux NEC, and $(1.9)$.)*

---

## 2. Theorem 1: Exterior-REC Essential-Spectrum No-Go and Linear-Warp Threshold

We first isolate a completely self-contained weighted Brooks essential-spectrum bound valid for **every** self-adjoint extension of $\Delta_f\rvert_{C_c^\infty(E^\circ)}$ on any exterior end $E$, covering both infinite and finite exterior weighted volume.

**Lemma 2 (Weighted Brooks bound on an exterior end, all self-adjoint extensions).**
*Let $X_n$ be a connected topological space containing a closed subset $E$ equipped with the structure of a smooth $n$-dimensional manifold with nonempty compact smooth boundary $\Sigma = \partial E$ (a finite nonempty point set if $n=1$) and interior $E^\circ = E \setminus \Sigma$ open in $X_n$, with a $C^2$ Riemannian metric $g$ on $E$ and $f \in C^2(E)$. Put $\mathrm{d}m := e^f\,\mathrm{dvol}_g$, and let $\tilde m$ be a positive Borel measure on $X_n$ whose restriction to $E^\circ$ equals $m\rvert_{E^\circ}$. Assume $(E, d_g)$ is complete and unbounded, and set $r(y) := d_g(y, \Sigma)$. Let $T$ be **any** self-adjoint operator on $L^2(X_n, \tilde m)$ extending $\Delta_f\rvert_{C_c^\infty(E^\circ)}$ (meaning $C_c^\infty(E^\circ) \subset \operatorname{dom}(T)$ upon extension by zero to $X_n$, and $T\phi = \Delta_f \phi$ for all $\phi \in C_c^\infty(E^\circ)$).*
1. *(Infinite exterior measure.) If $m(E^\circ) = \infty$ and*
   $$
   \mu_* := \limsup_{R \to \infty} \frac{1}{R} \log m\bigl(\{y \in E : 0 < r(y) < R\}\bigr) < \infty,
   \tag{2.1}
   $$
   *then $\sigma_{\mathrm{ess}}(T) \cap [0, \mu_*^2/4] \neq \emptyset$.*
2. *(Finite exterior measure.) If $m(E^\circ) < \infty$ and*
   $$
   \tau_* := \liminf_{R \to \infty} \Bigl(-\frac{1}{R} \log m\bigl(\{y \in E : r(y) \ge R\}\bigr)\Bigr) < \infty,
   \tag{2.2}
   $$
   *then $\sigma_{\mathrm{ess}}(T) \cap [0, \tau_*^2/4] \neq \emptyset$.*

*Proof.* We first record two metric-measure preliminaries. Because $X_n$ is connected and $E^\circ = E \setminus \Sigma$ is open in $X_n$, every connected component of $E$ intersects the compact manifold $\Sigma$; hence $E$ has finitely many connected components, $r(y) < \infty$ everywhere on $E$, and by the Hopf--Rinow theorem for locally compact complete length spaces every closed sublevel set $K_R := \{y \in E : r(y) \le R\}$ is compact and has finite $m$-measure. Moreover, for every $y \in E^\circ$, compactness of $\Sigma$ gives $x \in \Sigma$ with $d_g(y, x) = r(y) > 0$, and completeness of $(E, d_g)$ provides a unit-speed minimizing curve $\gamma : [0, r(y)] \to E$ from $x$ to $y$. Since $r(\gamma(s)) = s > 0$ for $s \in (0, r(y)]$, $\gamma((0, r(y)]) \subset E^\circ$ is a unit-speed geodesic. As $r$ is $1$-Lipschitz, Rademacher's theorem implies $r$ is differentiable $m$-a.e. on $E^\circ$ with $\lvert \nabla_g r \rvert_g \le 1$; differentiating $r(\gamma(s)) = s$ from the left at $s = r(y)$ gives $\langle \nabla_g r(y), \gamma'(r(y)) \rangle_g = 1$, hence $\lvert \nabla_g r \rvert_g = 1$ a.e. on $E^\circ$. By the coarea formula on any coordinate chart $U \Subset E^\circ$, $\int_{U \cap \{r = c\}} \lvert \nabla_g r \rvert_g\,\mathrm{dvol}_g = \int_{\{c\}} \mathcal{H}_g^{n-1}(U \cap \{r = t\})\,\mathrm{d}t = 0$ for every $c > 0$, whence $m(\{y \in E^\circ : r(y) = c\}) = 0$ for all $c > 0$. Note also that $(A + \alpha^2 B)/(C + B) \le \alpha^2 + A/C$ holds for all $A, B \ge 0$, $C > 0$, $\alpha > 0$, because $(\alpha^2 + A/C)(C + B) - (A + \alpha^2 B) = \alpha^2 C + AB/C \ge 0$.

*Step 1 (Nonnegative Friedrichs extension $T_0$ on $L^2(E^\circ, m)$).* Let $S_E := \Delta_f\rvert_{C_c^\infty(E^\circ)}$ as a densely defined symmetric operator on $L^2(E^\circ, m)$. By integration by parts, $\langle \phi, S_E \phi \rangle_m = \int_{E^\circ} \lvert \nabla_g \phi \rvert_g^2\,\mathrm{d}m \ge 0$ for all $\phi \in C_c^\infty(E^\circ)$. Let $T_0 \ge 0$ be the Friedrichs extension of $S_E$ on $L^2(E^\circ, m)$; its closed quadratic form is $q_0(u) = \int_{E^\circ} \lvert \nabla_g u \rvert_g^2\,\mathrm{d}m$ on $H_0^1(E^\circ, m)$ (the closure of $C_c^\infty(E^\circ)$ in the graph norm $(\lVert u \rVert_m^2 + q_0(u))^{1/2}$), and $\operatorname{dom}(T_0) = \{u \in H_0^1(E^\circ, m) : \Delta_f u \in L^2(E^\circ, m) \text{ distributionally on } E^\circ\}$ with $T_0 u = \Delta_f u$.

In case (1), fix any $\alpha > \mu_*/2$ (so $\alpha > 0$, as $m(E^\circ) = \infty$ implies $\mu_* \ge 0$) and any $\varepsilon > 0$. Choose $\alpha' \in (\mu_*/2, \alpha)$; then $V(R) := m(\{0 < r < R\}) \le C_0 e^{2\alpha' R}$ for all $R \ge 1$ and some $C_0 < \infty$. Given any $R_0 \ge 1$, since $V(R) \to \infty$ as $R \to \infty$, pick $R_1 > R_0 + 1$ so large that $V(R_1) - V(R_0 + 1) > 0$ and
$$
\frac{V(R_0 + 1) - V(R_0)}{V(R_1) - V(R_0 + 1)} < \frac{\varepsilon}{3}.
$$
Next, pick $R_2 > R_1 + 1$ so large that
$$
\frac{e^{-2\alpha R_2} V(R_2 + 1)}{e^{-2\alpha R_1}(V(R_1) - V(R_0 + 1))} \le \frac{C_0 e^{2\alpha'} e^{-2(\alpha - \alpha') R_2}}{e^{-2\alpha R_1}(V(R_1) - V(R_0 + 1))} < \frac{\varepsilon}{3}.
$$
Define the continuous piecewise-$C^1$ profile $h : [0, \infty) \to [0, \infty)$ by
$$
h(s) := \begin{cases}
0, & s \in [0, R_0] \cup [R_2 + 1, \infty), \\
(s - R_0)\,e^{-\alpha R_1}, & s \in [R_0, R_0 + 1], \\
e^{-\alpha R_1}, & s \in [R_0 + 1, R_1], \\
e^{-\alpha s}, & s \in [R_1, R_2], \\
(R_2 + 1 - s)\,e^{-\alpha R_2}, & s \in [R_2, R_2 + 1],
\end{cases}
$$
and set $u := h \circ r$. Since $r$ is $1$-Lipschitz, $u$ is Lipschitz with $\lvert \nabla_g u \rvert_g \le \lvert h'(r) \rvert$ a.e., supported in the compact set $\{R_0 \le r \le R_2 + 1\}$ contained in the precompact open shell $W := \{R_0 - \frac{1}{2} < r < R_2 + \frac{3}{2}\} \Subset E^\circ$. Since $m(\{r = c\}) = 0$ for all $c > 0$, setting $A := e^{-2\alpha R_1}(V(R_0+1)-V(R_0)) = e^{-2\alpha R_1} m(\{R_0 \le r \le R_0 + 1\})$, $B := \int_{\{R_1 \le r \le R_2\}} e^{-2\alpha r}\,\mathrm{d}m$, and $C := e^{-2\alpha R_1}(V(R_1) - V(R_0+1)) = e^{-2\alpha R_1} m(\{R_0 + 1 \le r \le R_1\}) > 0$, we obtain
$$
\int_W \lvert \nabla_g u \rvert_g^2\,\mathrm{d}m \le A + \alpha^2 B + e^{-2\alpha R_2} V(R_2 + 1), \qquad \int_W u^2\,\mathrm{d}m \ge C + B.
$$
By the elementary inequality above and the choices of $R_1, R_2$,
$$
\frac{\int_W \lvert \nabla_g u \rvert_g^2\,\mathrm{d}m}{\int_W u^2\,\mathrm{d}m} \le \alpha^2 + \frac{A}{C} + \frac{e^{-2\alpha R_2} V(R_2+1)}{C} < \alpha^2 + \frac{2\varepsilon}{3}.
$$

In case (2), $T(R) := m(\{r \ge R\}) > 0$ for all $R \ge 1$ (since $E$ is unbounded, $E^\circ$ contains nonempty open balls at arbitrarily large $r$, and $e^f > 0$), and $T(R) \to 0$ as $R \to \infty$ (hence $\tau_* \ge 0$). Fix $\alpha > \tau_*/2$, $\alpha' \in (\tau_*/2, \alpha)$, and $\varepsilon > 0$. Given $R_0 \ge 1$, choose $R_2 > R_0 + 2$ with $T(R_2) > e^{-2\alpha' R_2}$ and large enough that
$$
\frac{2\,e^{2\alpha(R_0+1)} T(R_0)}{e^{2(\alpha - \alpha') R_2}} < \frac{\varepsilon}{3}.
$$
Then choose $R_3 > R_2 + 1$ so large that $T(R_3) < \min\{\frac{1}{2}, \frac{\varepsilon}{6}\}\,T(R_2)$ (so $m(\{R_2 \le r \le R_3\}) = T(R_2) - T(R_3) \ge \frac{1}{2} T(R_2)$ because $m(\{r = R_3\}) = 0$). Define $h$ to vanish outside $(R_0, R_3+1)$, ramp linearly from $0$ to $e^{\alpha(R_0+1)}$ on $[R_0, R_0+1]$, equal $e^{\alpha s}$ on $[R_0+1, R_2]$, equal $e^{\alpha R_2}$ on $[R_2, R_3]$, and ramp linearly to $0$ on $[R_3, R_3+1]$. With $u = h \circ r$, $W := \{R_0 - \frac{1}{2} < r < R_3 + \frac{3}{2}\} \Subset E^\circ$, $A := e^{2\alpha(R_0+1)} T(R_0)$, $B := \int_{\{R_0+1 \le r \le R_2\}} e^{2\alpha r}\,\mathrm{d}m$, and $C := \frac{1}{2} e^{2\alpha R_2} T(R_2) > \frac{1}{2} e^{2(\alpha-\alpha') R_2}$, the same estimate gives $\int_W \lvert \nabla_g u \rvert_g^2\,\mathrm{d}m / \int_W u^2\,\mathrm{d}m \le \alpha^2 + A/C + 2 T(R_3)/T(R_2) < \alpha^2 + 2\varepsilon/3$.

In both cases, covering $\operatorname{supp}(u) \Subset W$ by finitely many coordinate charts, applying a smooth partition of unity, and convolving in charts with a standard mollifier (using continuity and strict positivity of $g$ and $e^f$ on $\overline{W}$) yields a nonzero $\phi \in C_c^\infty(W)$ with $\int_W \lvert \nabla_g \phi \rvert_g^2\,\mathrm{d}m < (\alpha^2 + \varepsilon) \int_W \phi^2\,\mathrm{d}m$. Iterating with $R_0^{(j+1)}$ strictly past the outer radius of $W^{(j)}$ produces nonzero functions $\phi_j \in C_c^\infty(W^{(j)}) \subset C_c^\infty(E^\circ) \subset \operatorname{dom}(T_0)$ with pairwise disjoint supports. For every nonzero $\phi \in \operatorname{span}\{\phi_j : j \ge 1\}$, $\langle \phi, T_0 \phi \rangle_m < (\alpha^2 + \varepsilon)\lVert \phi \rVert_m^2$. Since $T_0 \ge 0$, its spectral measure is supported on $[0, \infty)$, and Glazman's spectral-projection argument forces $\operatorname{rank} P_{T_0}([0, \alpha^2 + \varepsilon]) = \infty$ (if its rank were $N < \infty$, some nonzero $\phi \in \operatorname{span}\{\phi_1, \dots, \phi_{N+1}\}$ would lie in $\operatorname{ran} P_{T_0}((\alpha^2 + \varepsilon, \infty))$, giving $\langle \phi, T_0 \phi \rangle_m \ge (\alpha^2 + \varepsilon)\lVert \phi \rVert_m^2$, a contradiction). Because $[0, \alpha^2 + \varepsilon]$ is compact, infinite rank of $P_{T_0}([0, \alpha^2 + \varepsilon])$ implies $\sigma_{\mathrm{ess}}(T_0) \cap [0, \alpha^2 + \varepsilon] \neq \emptyset$ (otherwise every point of $\sigma(T_0) \cap [0, \alpha^2 + \varepsilon]$ would be an isolated eigenvalue of finite multiplicity, of which compactness allows only finitely many). Intersecting the nested nonempty compact sets $\sigma_{\mathrm{ess}}(T_0) \cap [0, \alpha^2 + \varepsilon]$ as $\alpha \downarrow \mu_*/2$ (resp. $\tau_*/2$) and $\varepsilon \downarrow 0$ yields a point $\lambda \in \sigma_{\mathrm{ess}}(T_0) \cap [0, \mu_*^2/4]$ (resp. $[0, \tau_*^2/4]$).

*Step 2 (Localizing a Weyl sequence of $T_0$ away from $\Sigma$).* By Weyl's criterion, choose $(u_j) \subset \operatorname{dom}(T_0) \subset H_0^1(E^\circ, m)$ with $\lVert u_j \rVert_m = 1$, $u_j \rightharpoonup 0$ weakly in $L^2(E^\circ, m)$, and $\lVert (T_0 - \lambda) u_j \rVert_m \to 0$. Then $\int_{E^\circ} \lvert \nabla_g u_j \rvert_g^2\,\mathrm{d}m = \langle u_j, T_0 u_j \rangle_m \to \lambda$, so $(u_j)$ is bounded in $H_0^1(E^\circ, m)$. Cover the compact set $K_{5/2}$ by finitely many coordinate charts $(U_\ell, \Phi_\ell)_{\ell=1}^M$ with $\overline{U_\ell} \subset \{r < 3\}$ such that each $\Phi_\ell(U_\ell)$ is either a bounded open ball in $\mathbb{R}^n$ (if $U_\ell \subset E^\circ$) or a bounded open half-ball in $\{x_n \ge 0\}$ (if $U_\ell$ meets $\Sigma$), and choose smooth functions $\rho_\ell \in C_c^\infty(U_\ell)$ with $\sum_{\ell=1}^M \rho_\ell \equiv 1$ on $K_{5/2}$. For each $u_j \in H_0^1(E^\circ, m)$, approximating $u_j$ by $\varphi_k \in C_c^\infty(E^\circ)$ gives $\rho_\ell \varphi_k \in C_c^\infty(U_\ell^\circ) \to \rho_\ell u_j$ in $H^1(\Phi_\ell(U_\ell^\circ))$ (where $U_\ell^\circ := U_\ell \cap E^\circ$ is a bounded open set in $\mathbb{R}^n$, and $g, e^f$ are uniformly comparable to the Euclidean metric and Lebesgue measure on $\overline{U_\ell}$). Hence $\rho_\ell u_j$ forms a bounded sequence in $H_0^1(\Phi_\ell(U_\ell^\circ))$ converging weakly to $0$ in $L^2(\Phi_\ell(U_\ell^\circ))$. By the Rellich--Kondrachov compactness of $H_0^1(\Phi_\ell(U_\ell^\circ)) \hookrightarrow L^2(\Phi_\ell(U_\ell^\circ))$ (requiring no boundary regularity on $\partial U_\ell^\circ$), $\lVert \rho_\ell u_j \rVert_{L^2(U_\ell^\circ, m)} \to 0$ for each $\ell$, so $\lVert u_j \rVert_{L^2(\{0 < r \le 5/2\}, m)} \to 0$.

Next, set $C_{1,2} := \{1 \le r \le 2\}$ and pick a smooth cutoff $\eta \in C_c^\infty(\{1/2 < r < 5/2\})$ with $0 \le \eta \le 1$ and $\eta \equiv 1$ on $C_{1,2}$. Testing $q_0(u_j, \eta^2 u_j) = \langle T_0 u_j, \eta^2 u_j \rangle_m$ (using $\eta^2 u_j \in H_0^1(E^\circ, m)$) and applying Cauchy--Schwarz and Young's inequality gives the Caccioppoli estimate
$$
\int_{C_{1,2}} \lvert \nabla_g u_j \rvert_g^2\,\mathrm{d}m \le \int_{E^\circ} \eta^2 \lvert \nabla_g u_j \rvert_g^2\,\mathrm{d}m \le 2\lVert T_0 u_j \rVert_m \lVert \eta^2 u_j \rVert_m + 4\lVert \nabla_g \eta \rVert_\infty^2 \lVert u_j \rVert_{L^2(\{0 < r \le 5/2\}, m)}^2 \longrightarrow 0.
$$
Pick $\chi \in C^\infty(E)$ with $0 \le \chi \le 1$, $\chi \equiv 0$ on $\{r \le 1\}$, and $\chi \equiv 1$ on $\{r \ge 2\}$ (so $\operatorname{supp}(\nabla_g \chi), \operatorname{supp}(\Delta_f \chi) \subset C_{1,2}$), and define $v_j := \chi u_j \in H_0^1(E^\circ, m)$. Because $1 - \chi$ is supported in $K_2$, $\lVert v_j - u_j \rVert_m \le \lVert u_j \rVert_{L^2(\{0 < r \le 2\}, m)} \to 0$, so $\lVert v_j \rVert_m \to 1$ and $v_j \rightharpoonup 0$ weakly in $L^2(E^\circ, m)$. By the product rule for $\Delta_f$ (tested against $\phi \in C_c^\infty(E^\circ)$ and verified in `verify.py`, check `T1_Lemma2_cutoff_product_rule`),
$$
\Delta_f v_j = \chi T_0 u_j - 2\langle \nabla_g \chi, \nabla_g u_j \rangle_g + (\Delta_f \chi) u_j \in L^2(E^\circ, m),
$$
with $\operatorname{supp}(v_j), \operatorname{supp}(\Delta_f v_j) \subset \{r \ge 1\}$ and
$$
\lVert (\Delta_f - \lambda) v_j \rVert_m \le \lVert (T_0 - \lambda) u_j \rVert_m + 2\lVert \nabla_g \chi \rVert_\infty \lVert \nabla_g u_j \rVert_{L^2(C_{1,2}, m)} + \lVert \Delta_f \chi \rVert_\infty \lVert u_j \rVert_{L^2(C_{1,2}, m)} \longrightarrow 0.
$$

*Step 3 ($v_j \in \operatorname{dom}(\overline{S_E})$, transferring the Weyl sequence to any self-adjoint extension $T$).* We show that $v_j \in \operatorname{dom}(S_E^{**}) = \operatorname{dom}(\overline{S_E})$ with $\overline{S_E} v_j = \Delta_f v_j$, i.e., $\langle \Delta_f v_j, w \rangle_m = \langle v_j, S_E^* w \rangle_m$ for every $w \in \operatorname{dom}(S_E^*)$ (where $w, h := S_E^* w = \Delta_f w \in L^2(E^\circ, m)$ distributionally). Since $\Delta_f$ has real coefficients, $T_0$ and $S_E^*$ commute with complex conjugation, so by splitting into real and imaginary parts it suffices to treat real-valued $v_j$ and $w$.

*Substep 3a ($w \in H^1_{\mathrm{loc}}(E^\circ)$).* Fix any coordinate ball $B \Subset E^\circ$ identified with an open Euclidean ball in $\mathbb{R}^n$ whose closure lies inside the chart. In these coordinates, $\mathrm{d}m = \rho\,\mathrm{d}x$ with $\rho := \sqrt{\det g}\,e^f \in C^2(\overline{B})$ strictly positive, $a^{ij} := \rho g^{ij} \in C^2(\overline{B})$ is symmetric and uniformly elliptic ($c_0 \lvert \xi \rvert^2 \le a^{ij}\xi_i\xi_j \le C_0 \lvert \xi \rvert^2$ on $\overline{B}$ with $c_0 > 0$), $L\phi := -\partial_i(a^{ij}\partial_j \phi)$ satisfies $\int_B w\,(L\phi)\,\mathrm{d}x = \int_B \tilde h\,\phi\,\mathrm{d}x$ for all $\phi \in C_c^\infty(B)$ (where $\tilde h := \rho h \in L^2(B)$). Fix any real $\theta \in C_c^\infty(B)$ and set $u := \theta w \in L^2(B)$, supported in $K_\theta := \operatorname{supp}(\theta) \Subset B$. Using $L(\theta\phi) = \theta L\phi - 2 a^{ij}(\partial_i\theta)(\partial_j\phi) + \phi L\theta$, every $\phi \in C_c^\infty(B)$ satisfies
$$
\int_B u\,(L\phi)\,\mathrm{d}x = \int_B (F_0\,\phi + F^j\,\partial_j\phi)\,\mathrm{d}x, \qquad F_0 := \theta \tilde h - (L\theta) w \in L^2(B), \quad F^j := 2 w\,a^{ij}\partial_i\theta \in L^2(B).
$$
Let $j \in C_c^\infty(B_1(0))$ be a nonnegative radial (hence even) mollifier with $\int j = 1$, set $j_\varepsilon(z) := \varepsilon^{-n} j(z/\varepsilon)$ for $0 < \varepsilon < \frac{1}{3}\operatorname{dist}(K_\theta, \partial B)$, and put $u_\varepsilon := j_\varepsilon * u \in C_c^\infty(B)$ and $\psi_\varepsilon := j_\varepsilon * u_\varepsilon \in C_c^\infty(B)$. Setting $I_1 := \int_B a^{ij}(\partial_i u_\varepsilon)(\partial_j u_\varepsilon)\,\mathrm{d}x$ and $I_2 := \int_B u\,(L\psi_\varepsilon)\,\mathrm{d}x$, testing the identity above with $\phi = \psi_\varepsilon$ and using evenness of $j_\varepsilon$ gives $\lvert I_2 \rvert \le \lVert F_0 \rVert_{L^2(B)} \lVert u \rVert_{L^2(B)} + \lVert F \rVert_{L^2(B)} \lVert \nabla u_\varepsilon \rVert_{L^2(B)}$. On the other hand, substituting $(\partial_i u_\varepsilon)(x) = -\int_B (\partial_i j_\varepsilon)(y - x)\,u(y)\,\mathrm{d}y$ into $I_1$ and expanding $L(j_\varepsilon * u_\varepsilon)(y) = -\partial_{y_i}\!\bigl(a^{ij}(y)\int_B j_\varepsilon(y - x)(\partial_j u_\varepsilon)(x)\,\mathrm{d}x\bigr)$ in $I_2$ yields the Friedrichs commutator identity
$$
I_1 - I_2 = \iint_{B \times B} \bigl(a^{ij}(y) - a^{ij}(x)\bigr)(\partial_i j_\varepsilon)(y - x)\,u(y)\,(\partial_j u_\varepsilon)(x)\,\mathrm{d}x\,\mathrm{d}y + \int_B (\partial_i a^{ij})(y)\,u(y)\,(j_\varepsilon * \partial_j u_\varepsilon)(y)\,\mathrm{d}y.
$$
Since $a^{ij} \in C^1(\overline{B})$ on the convex ball $\overline{B}$, $\lvert a^{ij}(y) - a^{ij}(x) \rvert \le M_a \lvert y - x \rvert$, so the integral kernel $K_\varepsilon^{ij}(x, y) := (a^{ij}(y) - a^{ij}(x))(\partial_i j_\varepsilon)(y - x)$ satisfies $\sup_x \int_B \lvert K_\varepsilon^{ij}(x, y) \rvert\,\mathrm{d}y \le M_a \int_{\mathbb{R}^n} \lvert \nabla j \rvert$ and $\sup_y \int_B \lvert K_\varepsilon^{ij}(x, y) \rvert\,\mathrm{d}x \le M_a \int_{\mathbb{R}^n} \lvert \nabla j \rvert$, independent of $\varepsilon$. By Schur's test and Young's inequality, $c_0 \lVert \nabla u_\varepsilon \rVert_{L^2(B)}^2 \le I_1 \le \lVert F_0 \rVert_{L^2} \lVert u \rVert_{L^2} + C_2 \lVert \nabla u_\varepsilon \rVert_{L^2}$, so $\sup_\varepsilon \lVert \nabla u_\varepsilon \rVert_{L^2(B)} < \infty$. Since $u_\varepsilon \to u$ in $L^2(B)$, weak compactness implies $u = \theta w \in H^1(B)$, hence $w \in H^1_{\mathrm{loc}}(E^\circ)$.

*Substep 3b (Gaffney radial cutoff).* For any $\eta_0 \in H^1(E^\circ, m)$ with compact support in $E^\circ$, approximating $\eta_0$ in $H^1$ by $\phi_k \in C_c^\infty(E^\circ)$ supported in a fixed precompact open neighborhood of $\operatorname{supp}(\eta_0)$ (and using $w \in H^1_{\mathrm{loc}}(E^\circ)$ to integrate $\int w \Delta_f \phi_k\,\mathrm{d}m = \int \langle \nabla_g w, \nabla_g \phi_k \rangle_g\,\mathrm{d}m$) yields $\int_{E^\circ} \langle \nabla_g w, \nabla_g \eta_0 \rangle_g\,\mathrm{d}m = \int_{E^\circ} h\,\eta_0\,\mathrm{d}m$. Pick $\tilde\chi \in C^\infty(E)$ with $0 \le \tilde\chi \le 1$, $\tilde\chi \equiv 0$ on $\{r \le 1/2\}$, and $\tilde\chi \equiv 1$ on $\{r \ge 1\}$. For each $R \ge 3$, define the $(1/R)$-Lipschitz cutoff $\zeta_R(y) := \max\{0, \min\{1, 2 - r(y)/R\}\}$ (so $\zeta_R \equiv 1$ on $\{r \le R\}$, $\zeta_R \equiv 0$ on $\{r \ge 2R\}$, and $\lvert \nabla_g \zeta_R \rvert_g \le 1/R$ a.e.), and set $\psi_R := \zeta_R \tilde\chi$ (compactly supported in $\{1/2 \le r \le 2R\} \Subset E^\circ$). Taking $\eta_0 = \psi_R^2 w$ and applying Young's inequality (noting $\nabla_g \tilde\chi$ and $\nabla_g \zeta_R$ have disjoint supports for $R \ge 3$) gives
$$
\int_{\{1 \le r \le R\}} \lvert \nabla_g w \rvert_g^2\,\mathrm{d}m \le \int_{E^\circ} \psi_R^2 \lvert \nabla_g w \rvert_g^2\,\mathrm{d}m \le 2\lVert h \rVert_m \lVert w \rVert_m + 4\bigl(\lVert \nabla_g \tilde\chi \rVert_\infty^2 + 1\bigr)\lVert w \rVert_m^2,
$$
so monotone convergence yields $\int_{\{r \ge 1\}} \lvert \nabla_g w \rvert_g^2\,\mathrm{d}m < \infty$. Now pair $v_j \in \operatorname{dom}(T_0)$ with $\psi_R^2 w \in H_0^1(E^\circ, m)$ (noting $\tilde\chi \equiv 1$ on $\operatorname{supp}(v_j) \cup \operatorname{supp}(\Delta_f v_j) \subset \{r \ge 1\}$ and $m(\{r = 1\}) = 0$) and pair $w$ with $\eta_0 = \zeta_R^2 v_j$ (compactly supported in $\{1 \le r \le 2R\} \Subset E^\circ$). Subtracting cancels $\int_{\{r \ge 1\}} \zeta_R^2 \langle \nabla_g v_j, \nabla_g w \rangle_g\,\mathrm{d}m$ identically and leaves
$$
\Bigl\lvert \int_{E^\circ} \zeta_R^2 \bigl((\Delta_f v_j) w - v_j h\bigr)\,\mathrm{d}m \Bigr\rvert \le \frac{2}{R}\Bigl(\lVert w \rVert_m \lVert \nabla_g v_j \rVert_m + \lVert v_j \rVert_m \lVert \nabla_g w \rVert_{L^2(\{r \ge 1\}, m)}\Bigr) \longrightarrow 0 \qquad (R \to \infty).
$$
By dominated convergence, $\int_{E^\circ} (\Delta_f v_j) w\,\mathrm{d}m = \int_{E^\circ} v_j h\,\mathrm{d}m$. Thus $v_j \in \operatorname{dom}(S_E^{**}) = \operatorname{dom}(\overline{S_E})$ with $\overline{S_E} v_j = \Delta_f v_j$.

Finally, because $\tilde m\rvert_{E^\circ} = m\rvert_{E^\circ}$, extension by zero defines an isometry $\iota : L^2(E^\circ, m) \hookrightarrow L^2(X_n, \tilde m)$. Since $T$ is self-adjoint (hence closed) and satisfies $T(\iota \phi) = \iota(S_E \phi)$ for all $\phi \in C_c^\infty(E^\circ)$, it follows that $\iota(\operatorname{dom}(\overline{S_E})) \subset \operatorname{dom}(T)$ with $T(\iota v) = \iota(\overline{S_E} v)$. For $j$ large enough that $\lVert v_j \rVert_m > 0$, the normalized sequence $\hat v_j := \iota(v_j / \lVert v_j \rVert_m) \in \operatorname{dom}(T)$ satisfies $\lVert \hat v_j \rVert_{\tilde m} = 1$, $\hat v_j \rightharpoonup 0$ weakly in $L^2(X_n, \tilde m)$, and $\lVert (T - \lambda)\hat v_j \rVert_{\tilde m} = \lVert (\Delta_f - \lambda) v_j \rVert_m / \lVert v_j \rVert_m \to 0$. By Weyl's criterion, $\lambda \in \sigma_{\mathrm{ess}}(T) \cap [0, \mu_*^2/4]$ (resp. $[0, \tau_*^2/4]$). $\square$

**Theorem 1 (Exterior-REC spin-2 no-go and linear-warp threshold).**
*Let $X_n$ be a connected topological $n$-manifold (possibly with singular loci) supporting a warped Minkowski background $(1.1)$ with $d \ge 3$, $n \ge 1$, $D = d + n$. Let $K \subset X_n$ be any compact subset, let $\Omega \subset X_n$ be a nonempty precompact open neighborhood of $K$ (taking $\Omega$ to be a small regular geodesic ball if $K = \emptyset$), and set $E := X_n \setminus \Omega$ and $\Sigma := \partial \Omega = \partial E$. Assume $E$ is a smooth $n$-manifold with smooth compact boundary $\Sigma$, $g$ is $C^3$ on $E$, $A$ is $C^2$ on $E$, and the REC $\operatorname{Ric}_f^{2-d}(g) \ge 0$ holds throughout $E$. Let $\nu_{\mathrm{ind}}$ be any nonnegative Borel measure on $X_n$ supported in $\overline{\Omega}$ and put $\mathrm{d}\tilde m = \mathrm{d}m + \mathrm{d}\nu_{\mathrm{ind}}$ on $X_n$ (assuming $m$ extends to a positive Borel measure on $X_n$). Suppose $m(E^\circ) = \infty$, and define*
$$
C_{d,n} := \begin{cases} D - 2, & n \ge 2, \\ \tfrac{1}{2}(d - 1), & n = 1. \end{cases}
\tag{2.3}
$$
*Let $T$ be any self-adjoint operator on $L^2(X_n, \tilde m)$ extending $\Delta_f\rvert_{C_c^\infty(E^\circ)}$.*
- **(a) Optical-metric criterion.** *Assume $(E, d_g)$ is complete (necessarily unbounded, since $m(E^\circ) = \infty$), write $r(y) := d_g(y, \Sigma)$, and set*
  $$
  \kappa_A := \max\Bigl\{0,\; \limsup_{r(y) \to \infty} \frac{A(y)}{r(y)}\Bigr\}.
  \tag{2.4}
  $$
  *If $\kappa_A < \infty$, then $\sigma_{\mathrm{ess}}(T) \cap [0, C_{d,n}^2 \kappa_A^2] \neq \emptyset$. In particular, if $T \ge 0$ then $m_g = (\inf \sigma(T))^{1/2} \le C_{d,n} \kappa_A$; whenever $\kappa_A = 0$ (including any $A$ bounded above on $E$, with no lower bound on $A$ required), $0 \in \sigma_{\mathrm{ess}}(T)$ (so $m_g = 0$ for every nonnegative $T$).*
- **(b) Physical-metric criterion.** *Assume $(E, d_{\hat g})$ is complete (necessarily unbounded), write $\hat r(y) := d_{\hat g}(y, \Sigma)$, and set*
  $$
  \lambda_* := \max\Bigl\{0,\; \limsup_{\hat r(y) \to \infty} \frac{e^{A(y)}}{\hat r(y)}\Bigr\}.
  \tag{2.5}
  $$
  *If $\lambda_* < \infty$, then $(E, d_g)$ is automatically complete and unbounded, and $\kappa_A \le \lambda_*$. Consequently $\sigma_{\mathrm{ess}}(T) \cap [0, C_{d,n}^2 \lambda_*^2] \neq \emptyset$; in particular, every sublinear warp factor $e^{A(y)} = o(d_{\hat g}(y, \Sigma))$ forces $0 \in \sigma_{\mathrm{ess}}(T)$ (hence $m_g = 0$ for every nonnegative extension $T$).*
- **(c) Ten-dimensional string-frame criterion.** *Let $d = 4$, $n = 6$, $D = 10$, with string-frame metric $\mathrm{d}s_{10,s}^2 = e^{2A_s} \eta_4 + \hat g_s$ and dilaton $\Phi$ ($g_s = e^\Phi$), related to Einstein frame by $\mathrm{d}s_{10,E}^2 = e^{-\Phi/2}\mathrm{d}s_{10,s}^2$. Then $A_E = A_s - \Phi/4$, the optical metric is $g = e^{-2A_s}\hat g_s$, and $\mathrm{d}m = e^{2A_s - 2\Phi}\,\mathrm{dvol}_{\hat g_s}$. If $(E, d_{\hat g_s})$ is complete, $A_s \le A_{s,\max} < \infty$ on $E$, and $m(E^\circ) = \infty$, then $(E, d_g)$ is complete and unbounded, and with $q_* := \max\{0, \limsup_{r(y) \to \infty} (-\Phi(y))/r(y)\}$ one has $\sigma_{\mathrm{ess}}(T) \cap [0, 4 q_*^2] \neq \emptyset$ (whenever $q_* < \infty$). In particular, if $g_s$ is bounded below by a positive constant (or decays subexponentially in $r$ or in $r_s := d_{\hat g_s}(\cdot, \Sigma)$), then $0 \in \sigma_{\mathrm{ess}}(T)$ (so $m_g = 0$ for every nonnegative $T$).*

*Proof.*
**(a)** *Case $n = 1$ (note REC is not even needed here).* Here $\Sigma$ is a finite nonempty set of points. Since $X_1$ is connected, every connected component of the complete $1$-manifold with boundary $E$ meets $\Sigma$, so $E$ has finitely many components, each isometric either to a compact interval $[0, L]$ (contributing finite $m$-measure) or to a half-line $[0, \infty)$ parametrized by $g$-arclength $r$ from $\Sigma$; at least one half-line occurs because $m(E^\circ) = \infty$. For any $\varepsilon > 0$, there exists $C_\varepsilon < \infty$ such that $A(y) \le (\kappa_A + \varepsilon) r(y) + C_\varepsilon$ on $E$, so $f(y) = (d-1)A(y) \le (d-1)(\kappa_A + \varepsilon) r(y) + (d-1) C_\varepsilon$. Integrating over the finitely many components gives $m(\{0 < r < R\}) \le C'_\varepsilon e^{(d-1)(\kappa_A + \varepsilon) R}$ for all $R \ge 1$. Thus $\mu_* \le (d-1)\kappa_A$, and Lemma 2(1) gives $\sigma_{\mathrm{ess}}(T) \cap [0, \frac{1}{4}(d-1)^2 \kappa_A^2] \neq \emptyset$.

*Case $n \ge 2$.* By Lemma 1(3), $\operatorname{Ric}_f^1(g) \ge 0$ on $E$. Let $\nu$ denote the unit normal vector field along $\Sigma$ pointing into $E$, and for $x \in \Sigma$ let $\gamma_x(t) := \exp_x(t \nu(x))$ denote the unit-speed $g$-geodesic issuing orthogonally from $\Sigma$. For every $y \in E^\circ$, compactness of $\Sigma$ provides $x \in \Sigma$ with $d_g(y, x) = r(y) > 0$, and completeness of $(E, d_g)$ provides a unit-speed minimizing curve $\gamma : [0, r(y)] \to E$ from $x$ to $y$. For all $t \in (0, r(y)]$, $d_g(\gamma(t), \Sigma) \ge r(y) - d_g(\gamma(t), y) = t > 0$, so $\gamma((0, r(y)]) \subset E^\circ$; thus $\gamma$ is a geodesic in $E^\circ$ meeting $\Sigma$ orthogonally at $x$ by first variation of arc length, i.e., $y = \gamma_x(r(y))$. Define the normal cut time
$$
t_{\mathrm{cut}}(x) := \sup\bigl\{t > 0 : \gamma_x\rvert_{[0,t]} \subset E,\; \gamma_x((0,t]) \subset E^\circ,\; r(\gamma_x(t)) = t\bigr\} \in (0, \infty],
$$
and put $\mathcal{U} := \{(x, t) \in \Sigma \times (0, \infty) : 0 < t < t_{\mathrm{cut}}(x)\}$. The map $\operatorname{Exp}_\Sigma(x, t) := \gamma_x(t)$ is $C^2$ (since $g$ is $C^3$) and a $C^2$ diffeomorphism from the open set $\mathcal{U}$ onto $E^\circ \setminus \operatorname{Cut}(\Sigma)$. Every point of $\operatorname{Cut}(\Sigma)$ is either a critical value (focal point) of $\operatorname{Exp}_\Sigma$---a set of measure zero by Sard's theorem---or reached by at least two distinct minimizing normal geodesics from $\Sigma$, where the $1$-Lipschitz function $r$ fails to be differentiable---a set of measure zero by Rademacher's theorem. Hence $m(\operatorname{Cut}(\Sigma)) = 0$.

Fix $x \in \Sigma$ and let $J(x, t) > 0$ be the Jacobian of $\operatorname{Exp}_\Sigma$ with respect to $\mathrm{dvol}_\Sigma \wedge \mathrm{d}t$ on $[0, t_{\mathrm{cut}}(x))$, with $J(x, 0) = 1$. Writing $S(t)$ for the shape operator of the parallel hypersurface at distance $t$ (solving the Riccati equation $S' + S^2 + R_g(\cdot, \gamma_x')\gamma_x' = 0$ with $S(0) = S_\Sigma(x)$ and $H(t) := \operatorname{tr} S(t) = J'/J$), taking the trace and applying Cauchy--Schwarz $\operatorname{tr}(S^2) \ge H^2/(n-1)$ yields $H' + H^2/(n-1) \le -\operatorname{Ric}_g(\gamma_x', \gamma_x')$. Putting $\varphi(t) := J(x, t)^{1/(n-1)} > 0$, so $\varphi'/\varphi = H/(n-1)$, we get $\varphi''/\varphi \le -\operatorname{Ric}_g(\gamma_x', \gamma_x')/(n-1)$. Following Wylie and Yeroshkin `[WY16]` (Sec. 2, Theorem 2.7, adapted here to a hypersurface with $f_{\mathrm{WY}} = -f$), define along $\gamma_x$ the density-weighted area factor and reparametrized coordinate
$$
\psi(t) := \varphi(t)\,e^{f(\gamma_x(t))/(n-1)}, \qquad s(t) := \int_0^t e^{2 f(\gamma_x(u))/(n-1)}\,\mathrm{d}u \qquad (0 \le t < t_{\mathrm{cut}}(x)).
\tag{2.6}
$$
Since $f$ is $C^2$ along $\gamma_x$, abbreviating $f(t) := f(\gamma_x(t))$ so $f''(t) = (\operatorname{Hess}_g f)(\gamma_x', \gamma_x')$, differentiating twice with respect to $s$ ($\frac{\mathrm{d}}{\mathrm{d}s} = e^{-2f/(n-1)} \frac{\mathrm{d}}{\mathrm{d}t}$) gives
$$
e^{4f/(n-1)} \frac{\psi_{ss}}{\psi} = \frac{\varphi''}{\varphi} + \frac{f''}{n-1} - \frac{(f')^2}{(n-1)^2} \le -\frac{1}{n-1}\Bigl(\operatorname{Ric}_g(\gamma_x', \gamma_x') - f'' + \frac{(f')^2}{n-1}\Bigr) = -\frac{1}{n-1}\operatorname{Ric}_f^1(\gamma_x', \gamma_x') \le 0.
\tag{2.7}
$$
Thus $s \mapsto \psi$ is concave on $[0, s(t_{\mathrm{cut}}(x)))$, so
$$
\psi(t) \le \psi(0) + \psi_s(0)\,s(t) \le M_1 + M_2\,s(t),
$$
where, by compactness of $\Sigma$, $M_1 := \max_{x \in \Sigma} e^{f(x)/(n-1)} < \infty$ and
$$
M_2 := \max_{x \in \Sigma} \max\Bigl\{0,\; e^{-f(x)/(n-1)}\,\frac{H_\Sigma(x) + \nu(f)(x)}{n-1}\Bigr\} < \infty.
$$
Raising to the $(n-1)$-st power gives $e^{f(\gamma_x(t))} J(x, t) = \psi(t)^{n-1} \le (M_1 + M_2 s(t))^{n-1}$. Given any $\varepsilon > 0$, set $\beta_\varepsilon := (D-2)(\kappa_A + \varepsilon) > 0$. There exists $C_1 < \infty$ such that $f(y) = (D-2)A(y) \le \beta_\varepsilon r(y) + C_1$ for all $y \in E$. Since $r(\gamma_x(u)) = u$ for $u \in [0, t_{\mathrm{cut}}(x))$,
$$
s(t) \le e^{2C_1/(n-1)} \int_0^t e^{2\beta_\varepsilon u/(n-1)}\,\mathrm{d}u \le C_2\,e^{2\beta_\varepsilon t/(n-1)},
$$
hence $(M_1 + M_2 s(t))^{n-1} \le C_3\,e^{2\beta_\varepsilon t}$ for a constant $C_3 < \infty$ independent of $x$ and $t$. (If $A \le A_{\max}$, then $s(t) \le e^{2(D-2)A_{\max}/(n-1)} t$, yielding polynomial growth $O((1+R)^n)$.) Integrating over $\mathcal{U} \cap \{t < R\}$ gives
$$
m\bigl(\{y \in E : 0 < r(y) < R\}\bigr) = \int_\Sigma \int_0^{\min\{R, t_{\mathrm{cut}}(x)\}} e^{f(\gamma_x(t))} J(x, t)\,\mathrm{d}t\,\mathrm{dvol}_\Sigma(x) \le \operatorname{vol}_\Sigma(\Sigma)\,\frac{C_3}{2\beta_\varepsilon}\,e^{2\beta_\varepsilon R}.
$$
Therefore $\mu_* \le 2\beta_\varepsilon = 2(D-2)(\kappa_A + \varepsilon)$ for every $\varepsilon > 0$, so $\mu_* \le 2(D-2)\kappa_A$. Lemma 2(1) yields $\sigma_{\mathrm{ess}}(T) \cap [0, (D-2)^2 \kappa_A^2] \neq \emptyset$.

**(b)** Fix any $\lambda > \lambda_*$ (so $\lambda > 0$). By $(2.5)$ and continuity of $e^A$ on compact $\hat r$-sublevel sets of the complete space $(E, d_{\hat g})$ (with compact $\Sigma$), there exists $C > 0$ such that
$$
e^{A(y)} \le \lambda\,\hat r(y) + C \qquad \text{for all } y \in E.
$$
Let $y \in E$ and let $\gamma : [0, L] \to E$ be any piecewise-$C^1$ curve parametrized by $g$-arclength with $\gamma(0) \in \Sigma$ and $\gamma(L) = y$. Define $u(t) := \int_0^t e^{A(\gamma(s))}\,\mathrm{d}s$. Since $\hat g = e^{2A} g$, $u(t)$ is the $\hat g$-length of $\gamma\rvert_{[0,t]}$, so $\hat r(\gamma(t)) \le u(t)$. Hence $u$ is piecewise $C^1$ with $u(0) = 0$ and $u'(t) = e^{A(\gamma(t))} \le \lambda u(t) + C$. Multiplying by $e^{-\lambda t}$ and integrating on $[0, L]$ gives $u(L) \le (C/\lambda)(e^{\lambda L} - 1)$. Taking the infimum over all such curves $\gamma$ yields
$$
\hat r(y) \le \frac{C}{\lambda}\bigl(e^{\lambda r(y)} - 1\bigr) \qquad \text{for all } y \in E.
\tag{2.8}
$$
If $(y_j)$ is any $d_g$-Cauchy sequence in $E$, then $r(y_j)$ is bounded, so by $(2.8)$ $\hat r(y_j)$ is bounded; by Hopf--Rinow in $(E, d_{\hat g})$, $(y_j)$ lies in a compact subset of $E$ and therefore has a convergent subsequence in the manifold topology (hence in $d_g$, as $e^A$ is continuous and strictly positive), so the full sequence converges in $E$. Thus $(E, d_g)$ is complete. Moreover, $E$ cannot be compact (else $m(E^\circ) < \infty$), so $\sup_E \hat r = \infty$, and $(2.8)$ implies $\sup_E r = \infty$. Finally, inserting $(2.8)$ into $e^{A(y)} \le \lambda \hat r(y) + C$ gives $e^{A(y)} \le C e^{\lambda r(y)}$, i.e., $A(y) \le \lambda r(y) + \log C$, so $\kappa_A \le \lambda$. Letting $\lambda \downarrow \lambda_*$ yields $\kappa_A \le \lambda_*$, and part (a) completes the proof.

**(c)** Writing $\mathrm{d}s_{10,E}^2 = e^{-\Phi/2}(e^{2A_s}\eta_4 + \hat g_s)$ gives $A_E = A_s - \Phi/4$, $\hat g_E = e^{-\Phi/2}\hat g_s$, $g = e^{-2A_E}\hat g_E = e^{-2A_s}\hat g_s$, and $\mathrm{d}m = e^{8A_E}\,\mathrm{dvol}_g = e^{8A_s - 2\Phi} e^{-6A_s}\,\mathrm{dvol}_{\hat g_s} = e^{2A_s - 2\Phi}\,\mathrm{dvol}_{\hat g_s}$. Since $A_s \le A_{s,\max}$ on $E$, $g \ge e^{-2A_{s,\max}} \hat g_s$, so $d_g(p, q) \ge e^{-A_{s,\max}} d_{\hat g_s}(p, q)$ for all $p, q \in E$; thus completeness of $(E, d_{\hat g_s})$ implies completeness of $(E, d_g)$ (and $r(y) \ge e^{-A_{s,\max}} r_s(y)$). Furthermore $A_E \le A_{s,\max} + \frac{1}{4}(-\Phi)$, so $\kappa_{A_E} \le q_*/4$, and part (a) with $C_{4,6} = 8$ gives $(8 \cdot q_*/4)^2 = 4 q_*^2$. $\square$

**Remark 1 (Comparison with prior bounds, sharpness, and $\mathrm{D}p$-brane / DGP applications).**
1. *Comparison with `[DT21]`/`[DDMT21]`/`[DDMT23]`/`[DDMT25]`.* Previous REC spectral bounds convert $\operatorname{Ric}_f^{2-d} \ge \Lambda_d$ into $\operatorname{Ric}_f^N \ge \Lambda_d - \frac{N+d-2}{(D-2)(N-n)} \sigma^2$ with $\sigma := \sup \lvert \nabla_g f \rvert_g$ (`[DDMT25]` Eq. (4.6); at $\Lambda_d = 0$, $N = \infty$, `[DDMT21]` Thm. 4.4 Eq. (4.20) yields $m_1^2 < \max\{\frac{3528}{25}(D-2)(\sup\lvert \mathrm{d}A \rvert_g)^2, \frac{704}{5} m_0^2\}$). That requires a *global* bound on $\lvert \mathrm{d}A \rvert_g$ and *global* REC, and yields a nonzero upper bound whenever $\sup \lvert \mathrm{d}A \rvert_g > 0$ (even if $\lvert \mathrm{d}A \rvert_g \to 0$ at infinity). Theorem 1 eliminates the $\sup \lvert \mathrm{d}A \rvert_g$ hypothesis completely and excises arbitrary compact O-plane/singularity/DGP cores $K$.
2. *Asymptotically flat, conical, DGP, and UV near-horizon $\mathrm{D}6$ backgrounds.* Any complete Ricci-flat or asymptotically flat/conical Minkowski compactification (including $\mathrm{D}p$-branes with the asymptotic $+1$, noncompact Calabi--Yau threefolds with localized $R^4$-induced Einstein--Hilbert terms as in `[AMV02]`, the 5D DGP model `[DGP00]`, and the original GRS model `[GRS00]` Eqs. (1)--(2) which is flat for $z > z_c$) has $A$ bounded above ($\lambda_* = 0$) and $m(E^\circ) = \infty$, so $m_g = 0$ immediately. At the UV end ($r_{\mathrm{coord}} \to \infty$) of pure near-horizon $\mathrm{D}p$-branes $H = (R/r_{\mathrm{coord}})^{7-p}$ ($p = 3, 4, 5, 6$; verified in Section 4 below): $\mathrm{D}6$ has $e^A \sim \hat r^{1/9}$ ($\lambda_* = 0$, optically complete) so $m_g = 0$; $\mathrm{D}5$ and $\mathrm{NS}5$ have $e^A = \hat r/(4R)$ ($\lambda_* = 1/(4R)$, exact linear borderline, optically complete), giving $m_g \le 8/(4R) = 2/R$ (exact gap $m_g = 1/R$); $\mathrm{D}4$ ($e^A \sim \hat r^9$) and $\mathrm{D}3$ ($e^A \sim e^{\hat r/R}$) are superlinear and optically incomplete, escaping Theorem 1. For $n = 1$, a flat 5D linear-dilaton half-line $A(t) = \kappa t$ ($\mu = e^{3\kappa t}$) has exact essential spectrum $[\frac{9}{4}\kappa^2, \infty)$, saturating $C_{4,1} = 3/2$ exactly.
3. *IR near-horizon $\mathrm{D}p$-brane continuum (`[DDMT23]` Sec. 4.1).* Near $r_{\mathrm{coord}} \to 0$ with $H = (R/r_{\mathrm{coord}})^{7-p}$ ($p = 3, 4, 5$), the optical distance $r$ diverges while the weighted measure $\mathrm{d}m \propto r_{\mathrm{coord}}\,\mathrm{d}r_{\mathrm{coord}}$ is finite: for $\mathrm{D}3$ ($r \sim R^2/r_{\mathrm{coord}}$) and $\mathrm{D}4$ ($r \sim 2 R^{3/2} r_{\mathrm{coord}}^{-1/2}$), $m(\{r \ge R_*\})$ decays polynomially ($R_*^{-2}$ resp. $R_*^{-4}$), so $\tau_* = 0$ and Lemma 2(2) rigorously forces $0 \in \sigma_{\mathrm{ess}}(T)$; for $\mathrm{D}5$ and $\mathrm{NS}5$ ($r = R \log(r_0/r_{\mathrm{coord}})$), $m(\{r \ge R_*\}) \propto e^{-2 R_*/R}$, so $\tau_* = 2/R$ and Lemma 2(2) gives $\sigma_{\mathrm{ess}}(T) \cap [0, 1/R^2] \neq \emptyset$ (matching the rough heuristic noted in `[DDMT23]` Sec. 4.1 without invoking an unproved weighted isocapacitary theorem).

---

## 3. Theorem 2: No Isolated Massive Graviton in Cohomogeneity-1 / Factorized-Density Warped Minkowski Vacua

To obtain $m_g > 0$ at infinite warped volume without violating REC outside a compact set, a warped Minkowski background must evade Theorem 1 either via exponential optical growth / linear-dilaton scaling ($\lambda_* > 0$) or via optical incompleteness with superlinear $e^A$ (such as an AdS-like UV boundary). We now prove that in all cohomogeneity-1 (more generally, factorized-density) warped Minkowski geometries with arbitrary interior smeared positive-tension branes, even when a strictly positive gap $m_0 > 0$ is achieved, the entire spin-2 tower is locked to the scale of $m_0$ via $m_k \le (k+1) m_0$.

### 3.1. Setup and Statement

Let $I = (a, b)$ with $-\infty \le a < b \le +\infty$. For $n \ge 2$, let $Y$ be a smooth compact connected $(n-1)$-manifold and put $X_n^\circ := (a, b) \times Y$; for $n = 1$, omit $Y$ and put $X_1^\circ := (a, b)$. Assume the warped Minkowski metric $(1.1)$ has optical internal metric
$$
g = \mathrm{d}t^2 + g_{ij}(t, \theta)\,\mathrm{d}\theta^i \mathrm{d}\theta^j \qquad (n \ge 2), \qquad g = \mathrm{d}t^2 \qquad (n = 1),
\tag{3.1}
$$
with radial warp factor $A = A(t)$ and, for $n \ge 2$, factorized fiber volume density $\sqrt{\det g_{ij}(t, \theta)} = v(t)\,\rho(\theta)$, where $v : (a, b) \to (0, \infty)$ is continuous, $\rho \in C^0(Y)$ is strictly positive with $\int_Y \rho(\theta)\,\mathrm{d}\theta = 1$ (for $n = 1$, set $v(t) \equiv 1$). Let $\mathcal{S} = \{t_i\} \subset (a, b)$ be a locally finite (possibly empty) set of interior brane slices such that $g_{ij}$ is continuous across $\mathcal{S}$ and $C^2$ on each connected component of $(a, b) \setminus \mathcal{S}$, and $A, v$ are continuous on $(a, b)$, $C^2$ on $(a, b) \setminus \mathcal{S}$, with finite one-sided derivatives at each $t_i \in \mathcal{S}$. Assume:
1. *(Bulk directional REC.)* On $(a, b) \setminus \mathcal{S}$, $\tilde T_{tt} := T_{tt} - \frac{1}{d} T_{\mathrm{ext}} e^{2A} = T_{MN} k_t^M k_t^N \ge 0$ (where $k_t = \partial_{x^0} + \partial_t$), i.e., $\operatorname{Ric}_f^{2-d}(g)(\partial_t, \partial_t) \ge 0$ by Lemma 1(1).
2. *(Interior brane junction.)* At each $t_i \in \mathcal{S}$, the one-dimensional effective measure
   $$
   \mu(t) := e^{(D-2)A(t)} v(t) > 0, \qquad F(t) := \tfrac{1}{2}\log \mu(t),
   \tag{3.2}
   $$
   satisfies $c_i := F'(t_i^-) - F'(t_i^+) \ge 0$. As verified in Lemma 3(2) below, this holds for every thin/smeared positive-tension spacetime-filling $p$-brane ($p \ge d-1$) located at $t = t_i$ with effective tension density $\tau_i \ge 0$, where $c_i = \frac{1}{2}\kappa_D^2 \tau_i e^{A(t_i)} \ge 0$ universally. *No condition is imposed on the tension at finite endpoints $a$ or $b$* (so negative-tension $\mathbb{Z}_2$-fixed end-of-the-world walls, such as $\mathrm{O}8$-planes, as well as smooth shrinking-sphere caps and singular $\mathrm{D}6$--$\mathrm{D}8$ or AdS boundaries, are all permitted at $a$ and $b$).

Define the maximal (Neumann/Cheeger) spin-2 quadratic form $\mathcal{E}(\psi) := \int_{X_n^\circ} \lvert \nabla_g \psi \rvert_g^2\,\mathrm{d}m$ on the maximal weighted Sobolev domain
$$
\operatorname{dom}(\mathcal{E}) := \bigl\{\psi \in L^2(X_n^\circ, m) \cap H^1_{\mathrm{loc}}(X_n^\circ) : \mathcal{E}(\psi) < \infty\bigr\},
\tag{3.3}
$$
and let $\Delta_f$ be the associated nonnegative self-adjoint operator on $L^2(X_n^\circ, m)$. Define likewise the one-dimensional radial operator $L_0$ on $L^2((a, b), \mu\,\mathrm{d}t)$ associated to $\mathcal{E}_0(\psi) := \int_a^b \lvert \psi'(t) \rvert^2 \mu(t)\,\mathrm{d}t$ on $\mathcal{E}_0^{\max} := \{\psi \in L^2((a, b), \mu) \cap H^1_{\mathrm{loc}}(a, b) : \mathcal{E}_0(\psi) < \infty\}$. *(If $X_n$ is obtained from $X_n^\circ$ by attaching a smooth compact cap $Z$ of codimension $q + 1 \ge 2$ where a sphere factor of $Y$ shrinks cleanly and $A$ remains continuous and bounded, then $Z$ has $2$-capacity zero---the standard radial logarithmic cutoff $\eta_\varepsilon(s) = \log(s/\varepsilon^2)/\log(1/\varepsilon)$ on $[\varepsilon^2, \varepsilon]$ has $\int_{\varepsilon^2}^\varepsilon \lvert \eta_\varepsilon' \rvert^2 s^q\,\mathrm{d}s = O((\log(1/\varepsilon))^{-1}) \to 0$ for $q \ge 1$---so $\operatorname{dom}(\mathcal{E})$ agrees with the standard Sobolev/Cheeger domain on $X_n$. Likewise, at a finite regular endpoint where $\mu$ is smooth and bounded away from $0$, $\operatorname{dom}(\mathcal{E})$ enforces the physical Neumann boundary condition $\partial_t \psi = 0$.)*

**Theorem 2 (No parametric spin-2 mass hierarchy in cohomogeneity-1 warped Minkowski vacua).**
*Under the assumptions above ($d \ge 3$, $n \ge 1$):*
- **(a) Convexity and Darboux positivity.** *The function $U(t) := \mu(t)^{-1/(d-1)} > 0$ is globally convex on $(a, b)$, and the Darboux potential $V_D := (F')^2 - F''$ is nonnegative on $(a, b) \setminus \mathcal{S}$ with $V_D(t) \ge \frac{d-3}{d-1} F'(t)^2 \ge 0$.*
- **(b) Universal mass-ratio bound (infinite warped volume).** *If $m(X_n^\circ) = \int_a^b \mu(t)\,\mathrm{d}t = \infty$, then the $0$-indexed spin-2 min-max masses $(1.6)$ of the full operator $\Delta_f$ satisfy*
  $$
  m_k(\Delta_f) \le (k + 1)\, m_0(\Delta_f) \qquad \text{for all } k \ge 1.
  \tag{3.4}
  $$
  *In particular, $m_1(\Delta_f) \le 2\, m_0(\Delta_f)$: no parametric hierarchy $0 < m_0 \ll m_1$ can occur, and if $m_0 = 0$ then $\inf \sigma_{\mathrm{ess}}(\Delta_f) = 0$.*
- **(c) Finite warped volume (radial bigravity).** *If $\int_a^b \mu(t)\,\mathrm{d}t < \infty$, then $m_0(\Delta_f) = m_0(L_0) = 0$ (constant zero mode), and the radial sector satisfies $m_k(L_0) \le k\, m_1(L_0)$ for all $k \ge 2$ (in particular $m_k(\Delta_f) \le k\, m_1(\Delta_f)$ when $n = 1$).*
- **(d) Geometric lower bound for finite optical length with an AdS-like end.** *If $L := b - a < \infty$ and $U(a^+) = 0$ (or symmetrically $U(b^-) = 0$), then $\int_a^b \mu(t)\,\mathrm{d}t = \infty$, $V_D(t) \ge \frac{(d-1)(d-3)}{4(t-a)^2}$ on $(a, b) \setminus \mathcal{S}$, and*
  $$
  m_k(L_0) \ge \frac{j_{(d-2)/2,\, k+1}}{L} \qquad (k = 0, 1, 2, \dots), \qquad m_0(\Delta_f) \ge \frac{j_{(d-2)/2,\, 1}}{L} > 0,
  \tag{3.5}
  $$
  *where $j_{\nu, \ell}$ denotes the $\ell$-th positive zero of the Bessel function $J_\nu$ (so $j_{1/2, k+1} = (k+1)\pi$ for $d = 3$).*

### 3.2. Proof of Theorem 2

We break the proof into four self-contained lemmas.

**Lemma 3 (Convexity of $U$, Darboux potential, and universal smeared-brane Israel junction).**
1. *On $(a, b) \setminus \mathcal{S}$, for $n \ge 2$ let $K_{ij} := \frac{1}{2}\partial_t g_{ij}$, $H := g^{ij} K_{ij} = v'/v$, and $K_{0,ij} := K_{ij} - \frac{H}{n-1} g_{ij}$. Allowing a general external Einstein curvature $R_{\mu\nu}(\bar g) = \Lambda_d \bar g_{\mu\nu}$ (so $\operatorname{Ric}_f^{2-d}(g)_{tt} = \kappa_D^2 \tilde T_{tt} + \Lambda_d$), we have*
   $$
   \frac{U''}{U} = \frac{\kappa_D^2 \tilde T_{tt} + \Lambda_d + \lvert K_0 \rvert_g^2}{d - 1} + \frac{D - 2}{(d - 1)^2 (n - 1)}\bigl((n - 1) A' + H\bigr)^2 \qquad (n \ge 2),
   \tag{3.6}
   $$
   *and $U''/U = (\kappa_D^2 \tilde T_{tt} + \Lambda_d)/(d - 1)$ for $n = 1$. Moreover, for all $n \ge 1$,*
   $$
   V_D := (F')^2 - F'' = \frac{d - 1}{2}\frac{U''}{U} + \frac{d - 3}{d - 1}(F')^2.
   \tag{3.7}
   $$
   *Hence at $\Lambda_d = 0$ with $\tilde T_{tt} \ge 0$, $U'' \ge 0$ and $V_D \ge \frac{d-3}{d-1}(F')^2 \ge 0$ for all $d \ge 3$.*
2. *Across an interior slice $t = t_i$ carrying a thin/smeared $p$-brane wrapping $\mathbb{R}^{1,d-1}$ and $q = p - (d-1) \in \{0, \dots, n-1\}$ internal tangential directions, with surface stress tensor $S^\mu{}_\nu = -\tau_i \delta^\mu{}_\nu$, $S^k{}_l = -\tau_i P^k{}_l$ ($\operatorname{tr} P = q$), the $D$-dimensional Israel junction condition $[\hat K^A{}_B] = -\kappa_D^2(S^A{}_B - \frac{1}{D-2} S^C{}_C \delta^A{}_B)$ (with $[X] := X(t_i^+) - X(t_i^-)$) gives*
   $$
   [A'] = \frac{n - q - 2}{D - 2}\,\kappa_D^2 \tau_i e^{A(t_i)}, \qquad [H] = -(n - q - 1)\,\kappa_D^2 \tau_i e^{A(t_i)},
   \tag{3.8}
   $$
   *and therefore, independently of $d$, $n$, and $q$,*
   $$
   c_i := F'(t_i^-) - F'(t_i^+) = \tfrac{1}{2}\kappa_D^2 \tau_i e^{A(t_i)}, \qquad \frac{[U'(t_i)]}{U(t_i)} = \frac{2}{d - 1}\,c_i = \frac{\kappa_D^2 \tau_i}{d - 1}\,e^{A(t_i)}.
   \tag{3.9}
   $$

*Proof.*
(1) For $g = \mathrm{d}t^2 + g_{ij}\,\mathrm{d}\theta^i\mathrm{d}\theta^j$, the Gauss--Riccati formula gives $R_{tt}(g) = -H' - \lvert K \rvert_g^2 = -H' - \frac{H^2}{n-1} - \lvert K_0 \rvert_g^2$ ($n \ge 2$) and $R_{tt}(g) = 0$ ($n = 1$). Since $\nabla_t \nabla_t A = A''$, Lemma 1(1) gives $-(D-2)A'' - H' = \kappa_D^2 \tilde T_{tt} + \Lambda_d + \lvert K_0 \rvert_g^2 + \frac{H^2}{n-1} - (D-2)(A')^2$. Now $\mu'/\mu = (D-2)A' + H$ and $(\mu'/\mu)' = (D-2)A'' + H'$. Since $U = \mu^{-1/(d-1)}$, we have $U'/U = -\frac{1}{d-1}(\mu'/\mu)$ and $U''/U = -\frac{1}{d-1}(\mu'/\mu)' + \frac{1}{(d-1)^2}(\mu'/\mu)^2$. Substituting $(\mu'/\mu)'$ and collecting the $(A')^2$, $A' H$, and $H^2$ terms yields $(3.6)$ identically (verified in `verify.py`, check `T2_Upp_over_U`; for $n = 1$, $H = K_0 = 0$ and $D - 2 = d - 1$ cancel $(A')^2$ immediately). Since $F' = \frac{1}{2}(\mu'/\mu) = -\frac{d-1}{2}(U'/U)$, differentiating gives $F'' = -\frac{d-1}{2}(U''/U) + \frac{d-1}{2}(U'/U)^2 = -\frac{d-1}{2}(U''/U) + \frac{2}{d-1}(F')^2$, so $(F')^2 - F'' = \frac{d-1}{2}(U''/U) + (1 - \frac{2}{d-1})(F')^2$, which is $(3.7)$.

(2) In proper normal coordinate $\mathrm{d}\hat t = e^A\,\mathrm{d}t$, the induced metric on $\{t = t_i\}$ is $\gamma_{\mu\nu} = e^{2A}\eta_{\mu\nu}$, $\gamma_{kl} = e^{2A} g_{kl}$, so the extrinsic curvature $\hat K_{AB} = \frac{1}{2}\partial_{\hat t}\gamma_{AB}$ has components $\hat K^\mu{}_\nu = e^{-A} A' \delta^\mu{}_\nu$ and $\hat K^k{}_l = e^{-A}(A'\delta^k{}_l + K^k{}_l)$. With $S^C{}_C = -\tau_i(d + q)$, evaluating the external and internal trace of $[\hat K^A{}_B] = -\kappa_D^2(S^A{}_B - \frac{1}{D-2} S^C{}_C \delta^A{}_B)$ gives $(3.8)$ (using $d + q - (D - 2) = q - n + 2$). Then $c_i = -[F'] = -\frac{1}{2}((D-2)[A'] + [H]) = -\frac{1}{2}\kappa_D^2 \tau_i e^{A(t_i)}((n - q - 2) - (n - q - 1)) = \frac{1}{2}\kappa_D^2 \tau_i e^{A(t_i)}$. Since $U' = -\frac{2}{d-1} U F'$ and $U$ is continuous at $t_i$, $[U'(t_i)] = \frac{2}{d-1} U(t_i) c_i \ge 0$. Combining $U'' \ge 0$ on $(a, b) \setminus \mathcal{S}$, continuity of $U$, and $U'(t_i^+) \ge U'(t_i^-)$ at every $t_i \in \mathcal{S}$, the one-sided derivative of $U$ is nondecreasing on all of $(a, b)$, so $U$ is convex on $(a, b)$. $\square$

*(Remark on smeared $\mathrm{D}3$-branes: for $d = 4$, $n = 6$, $q = 0$, $(3.8)$ gives $[A'] = +\frac{1}{2}\kappa_{10}^2 \tau_i e^A > 0$ while $[H] = -5\kappa_{10}^2 \tau_i e^A < 0$; the two opposite jumps combine to $c_i = +\frac{1}{2}\kappa_{10}^2 \tau_i e^A > 0$.)*

**Lemma 4 (Darboux factorization and universal $C_c^\infty(a, b)$ core for $Q^*$).**
*Let $\mu : (a, b) \to (0, \infty)$ be continuous, piecewise $C^2$ off a locally finite set $\mathcal{S} = \{t_i\} \subset (a, b)$, such that $U := \mu^{-1/(d-1)}$ ($d \ge 3$) is convex on $(a, b)$ (so $F := \frac{1}{2}\log\mu$ obeys $V_D := (F')^2 - F'' \ge 0$ on $(a, b) \setminus \mathcal{S}$ and $c_i := F'(t_i^-) - F'(t_i^+) \ge 0$). Define $Q : \operatorname{dom}(Q) \subset L^2(a, b) \to L^2(a, b)$ by*
$$
\operatorname{dom}(Q) := \bigl\{\Psi \in L^2(a, b) : \mu^{-1/2}\Psi \in \mathcal{E}_0^{\max}\bigr\}, \qquad Q\Psi := \mu^{1/2}(\mu^{-1/2}\Psi)' = \Psi' - F'\Psi.
\tag{3.10}
$$
*Then:*
1. *$Q$ is densely defined and closed, $L_0$ is unitarily equivalent to $Q^* Q$ via $\Psi = \mu^{1/2}\psi$, and $\operatorname{ker} Q^* = \{0\}$, while $\operatorname{ker} Q = \operatorname{span}\{\mu^{1/2}\}$ if $\int_a^b \mu < \infty$ and $\operatorname{ker} Q = \{0\}$ if $\int_a^b \mu = \infty$.*
2. *$C_c^\infty(a, b)$ is a core for $Q^*$. Consequently, $Q Q^*$ equals the Friedrichs extension $H_D^{\mathrm{Dir}}$ of the quadratic form*
   $$
   q_D(w) := \int_a^b \bigl(\lvert w'(t) \rvert^2 + V_D(t)\lvert w(t) \rvert^2\bigr)\,\mathrm{d}t + \sum_{t_i \in \mathcal{S}} c_i \lvert w(t_i) \rvert^2, \qquad w \in C_c^\infty(a, b).
   \tag{3.11}
   $$
3. *For every $k \ge 0$, if $\int_a^b \mu = \infty$ then $\mu_k(L_0) = \mu_k(H_D^{\mathrm{Dir}})$; if $\int_a^b \mu < \infty$ then $\mu_0(L_0) = 0$ and $\mu_{k+1}(L_0) = \mu_k(H_D^{\mathrm{Dir}})$.*

*Proof.*
(1) Since $\mu$ and $\mu^{-1}$ are locally bounded and locally Lipschitz on $(a, b)$, $C_c^\infty(a, b) \subset \operatorname{dom}(Q)$ and the unitary map $J : L^2((a, b), \mu) \to L^2(a, b)$, $J\psi = \mu^{1/2}\psi$, maps $\mathcal{E}_0^{\max}$ onto $\operatorname{dom}(Q)$ with $\mathcal{E}_0(\psi) = \lVert Q(J\psi) \rVert_{L^2}^2$. If $\Psi_j \to \Psi$ and $Q\Psi_j \to h$ in $L^2(a, b)$, then $\psi_j := \mu^{-1/2}\Psi_j \to \psi := \mu^{-1/2}\Psi$ and $\psi_j' = \mu^{-1/2} Q\Psi_j \to \mu^{-1/2} h$ in $L^2_{\mathrm{loc}}(a, b)$, so $\psi \in H^1_{\mathrm{loc}}(a, b)$ with $\psi' = \mu^{-1/2} h$, i.e., $\Psi \in \operatorname{dom}(Q)$ and $Q\Psi = h$. Thus $Q$ is closed, and $J L_0 J^{-1} = Q^* Q$ (which is self-adjoint by von Neumann's theorem). Clearly $Q\Psi = 0 \iff (\mu^{-1/2}\Psi)' = 0 \iff \Psi \in \operatorname{span}\{\mu^{1/2}\}$, giving the description of $\operatorname{ker} Q$.

(2) For any $w \in \operatorname{dom}(Q^*)$, testing against $\Psi \in C_c^\infty(a, b)$ shows $w' = -Q^* w - F' w$ in distributions; since $F' \in L^\infty_{\mathrm{loc}}(a, b)$, we have $w \in H^1_{\mathrm{loc}}(a, b)$ and $Q^* w = -w' - F' w = -\mu^{-1/2}(\mu^{1/2} w)'$. In particular $C_c^\infty(a, b) \subset \operatorname{dom}(Q^*)$, and for every $w \in H^1_{\mathrm{loc}}(a, b)$ and every compact $[\alpha, \beta] \subset (a, b)$ with $\alpha, \beta \notin \mathcal{S}$, expanding $\lvert w' + F' w \rvert^2$ and integrating $F'(\lvert w \rvert^2)'$ by parts across $\mathcal{S} \cap (\alpha, \beta)$ gives
$$
\int_\alpha^\beta \bigl(\lvert w' \rvert^2 + V_D \lvert w \rvert^2\bigr)\,\mathrm{d}t + \sum_{t_i \in (\alpha, \beta)} c_i \lvert w(t_i) \rvert^2 = \int_\alpha^\beta \lvert Q^* w \rvert^2\,\mathrm{d}t - F'(\beta)\lvert w(\beta) \rvert^2 + F'(\alpha)\lvert w(\alpha) \rvert^2.
\tag{3.12}
$$
In particular, $\lVert Q^* \phi \rVert_{L^2}^2 = q_D(\phi)$ for all $\phi \in C_c^\infty(a, b)$. Moreover, for any $\Psi \in \operatorname{dom}(Q)$ and $w \in \operatorname{dom}(Q^*)$, integrating by parts on $[\alpha, \beta]$ gives $\int_\alpha^\beta \bigl((Q\Psi)\bar w - \Psi \overline{Q^* w}\bigr)\,\mathrm{d}t = \Psi(\beta)\bar w(\beta) - \Psi(\alpha)\bar w(\alpha)$.

Fix $w \in \operatorname{dom}(Q^*)$ and write $g := Q^* w \in L^2(a, b)$ and fix $t_0 \in (a, b)$. We analyze the right endpoint $b$ (the left endpoint $a$ is identical under $t \mapsto -t$): since $U > 0$ is convex on $(a, b)$, its limit $U(b^-) \in [0, \infty]$ exists and its one-sided derivative $U'(t)$ is nondecreasing, with $F' = -\frac{d-1}{2} U'/U$. We examine all possible cases for $(b, U(b^-))$:

- *Case 1: $b = +\infty$ (any $U(+\infty) \in [0, \infty]$).* Choose smooth cutoffs $\chi_R \in C^\infty(a, \infty)$ with $0 \le \chi_R \le 1$, $\chi_R(t) = 1$ for $t \le R$, $\chi_R(t) = 0$ for $t \ge 2R$, and $\lvert \chi_R' \rvert \le 2/R$. Then $\chi_R w \to w$ in $L^2$ and $Q^*(\chi_R w) = \chi_R Q^* w - \chi_R' w \to Q^* w$ in $L^2$ because $\lVert \chi_R' w \rVert_{L^2}^2 \le 4 R^{-2} \int_R^{2R} \lvert w \rvert^2\,\mathrm{d}t \to 0$ as $R \to \infty$.

- *Case 2: $b < \infty$ and $U(b^-) = 0$.* By convexity of $U$, for all $t \in (t_0, b)$ we have $0 = U(b^-) \ge U(t) + U'(t^+)(b - t)$, so $U'(t^+) \le -U(t)/(b - t) < 0$ and hence $F'(t^+) \ge \frac{d-1}{2(b-t)} \ge \frac{1}{b-t} > 0$ (as $d \ge 3$). In $(3.12)$ with $\alpha = t_0$, dropping $V_D \ge 0$, $c_i \ge 0$, and $-F'(\beta)\lvert w(\beta) \rvert^2 \le 0$ gives $\int_{t_0}^b \lvert w' \rvert^2\,\mathrm{d}t \le \lVert g \rVert_{L^2}^2 + F'(t_0)\lvert w(t_0) \rvert^2 < \infty$. Thus $w \in H^1(t_0, b)$, so $w(b^-)$ exists finitely and $F' w = -g - w' \in L^2(t_0, b)$. Because $F'(t) \ge (b - t)^{-1} \notin L^2(t_0, b)$, we must have $w(b^-) = 0$.

- *Case 3: $b < \infty$ and $U(b^-) \in (0, \infty)$.* Here $\mu = U^{-(d-1)}$ is bounded above and below by positive constants on $[t_0, b)$. Pick $\eta \in C^\infty(a, b)$ vanishing near $a$ with $\eta \equiv 1$ on $[t_0, b)$; then $\Psi_0 := \mu^{1/2}\eta \in \operatorname{dom}(Q)$ (as $Q\Psi_0 = \mu^{1/2}\eta' \in C_c^\infty(a, b)$), so $0 = \lim_{\beta \uparrow b} \Psi_0(\beta)\bar w(\beta)$ gives $w(b^-) = 0$. Since $U$ is convex with finite $U(b^-)$, $U'(t) \ge U'(t_0^+) > -\infty$ for $t > t_0$. If $U'(b^-) < +\infty$, then $F'$ is bounded on $[t_0, b)$, so $F'(\beta)\lvert w(\beta) \rvert^2 \to 0$. If $U'(b^-) = +\infty$, then $U'(t^-) > 0$ near $b$; integrating $(\mu^{1/2} w)' = -\mu^{1/2} g$ on $[\beta, b)$ (using $\mu(s)^{1/2} w(s) \to 0$) and applying Cauchy--Schwarz yields $\mu(\beta)\lvert w(\beta) \rvert^2 \le \bigl(\int_\beta^b \mu(s)\,\mathrm{d}s\bigr)\lVert g \rVert_{L^2(\beta, b)}^2$. By convexity, $U(s) \ge U(\beta) + U'(\beta^+)(s - \beta)$ for $s \in [\beta, b)$, so (as $d \ge 3$)
  $$
  \int_\beta^b \mu(s)\,\mathrm{d}s \le \int_\beta^\infty \bigl(U(\beta) + U'(\beta^+)(s - \beta)\bigr)^{-(d-1)}\,\mathrm{d}s = \frac{U(\beta)^{-(d-2)}}{(d - 2) U'(\beta^+)}.
  \tag{3.13}
  $$
  Multiplying by $\lvert F'(\beta^+) \rvert / \mu(\beta) = \frac{d-1}{2}\frac{U'(\beta^+)}{U(\beta)} U(\beta)^{d-1} = \frac{d-1}{2} U'(\beta^+) U(\beta)^{d-2}$ cancels $U$ and $U'$ completely:
  $$
  \lvert F'(\beta^+) \rvert\,\lvert w(\beta) \rvert^2 \le \frac{d - 1}{2(d - 2)}\,\lVert g \rVert_{L^2(\beta, b)}^2 \longrightarrow 0 \qquad (\beta \uparrow b).
  \tag{3.14}
  $$
  In either subcase, $(3.12)$ yields $w \in H^1(t_0, b)$ with $w(b^-) = 0$.

- *Case 4: $b < \infty$ and $U(b^-) = +\infty$.* Then $U'(t^+) > 0$ for all $t$ close to $b$, so $(3.13)$ holds and implies $\int_{t_0}^b \mu(s)\,\mathrm{d}s < \infty$. Hence $\Psi_0 := \mu^{1/2}\eta \in \operatorname{dom}(Q)$ again, forcing $\lim_{s \uparrow b} \mu(s)^{1/2} w(s) = 0$. Since $\int_\beta^b \mu^{1/2}\lvert g \rvert \le (\int_\beta^b \mu)^{1/2}\lVert g \rVert_{L^2} < \infty$, integrating $(\mu^{1/2} w)' = -\mu^{1/2} g$ on $[\beta, b)$ yields $(3.14)$ identically, so $(3.12)$ again gives $w \in H^1(t_0, b)$. Thus $w(b^-)$ exists finitely and $F' w = -g - w' \in L^2(t_0, b)$. By Cauchy--Schwarz, $\int_{t_0}^\beta \lvert U'/U \rvert^2\,\mathrm{d}t \ge (\beta - t_0)^{-1}(\log(U(\beta)/U(t_0)))^2 \to +\infty$ as $\beta \uparrow b$, so $F' \notin L^2(t_0, b)$, forcing $w(b^-) = 0$.

In all three finite-$b$ cases (Cases 2--4), $w \in H^1(t_0, b)$ and $w(b^-) = 0$, so by Cauchy--Schwarz $\lvert w(t) \rvert^2 \le (b - t)\int_t^b \lvert w' \rvert^2\,\mathrm{d}s$. Taking smooth cutoffs $\chi_\varepsilon$ with $0 \le \chi_\varepsilon \le 1$, $\chi_\varepsilon = 1$ on $(a, b - 2\varepsilon]$, $\chi_\varepsilon = 0$ on $[b - \varepsilon, b)$, and $\lvert \chi_\varepsilon' \rvert \le 2/\varepsilon$, we obtain
$$
\int_{b - 2\varepsilon}^{b - \varepsilon} \lvert \chi_\varepsilon' w \rvert^2\,\mathrm{d}t \le \frac{4}{\varepsilon^2}\cdot \varepsilon \cdot (2\varepsilon)\int_{b - 2\varepsilon}^b \lvert w' \rvert^2\,\mathrm{d}s = 8 \int_{b - 2\varepsilon}^b \lvert w' \rvert^2\,\mathrm{d}s \longrightarrow 0 \qquad (\varepsilon \downarrow 0),
$$
so $Q^*(\chi_\varepsilon w) = \chi_\varepsilon Q^* w - \chi_\varepsilon' w \to Q^* w$ in $L^2$. Applying the same truncation at $a$ yields a sequence $w_j \in H^1_c(a, b)$ (compactly supported in $(a, b)$) converging to $w$ in the graph norm of $Q^*$. Since $F' \in L^\infty_{\mathrm{loc}}(a, b)$, standard mollification of each $w_j$ inside $(a, b)$ approximates $w_j$ in $H^1$ (hence in the graph norm of $Q^*$) by functions in $C_c^\infty(a, b)$. Thus $C_c^\infty(a, b)$ is a core for $Q^*$, so $Q Q^*$ is the Friedrichs extension $H_D^{\mathrm{Dir}}$ of $q_D$ by Kato's first representation theorem.

From this we also obtain $\operatorname{ker} Q^* = \{0\}$: if $Q^* w = 0$, then $q_D(w) = 0$ implies $w' = 0$, so $w$ is constant; if either $a$ or $b$ is finite then $w = 0$ by $w(e) = 0$, while if $(a, b) = \mathbb{R}$ then $w \in L^2(\mathbb{R})$ forces $w = 0$.

(3) By the polar decomposition $Q = W \lvert Q \rvert$ of the closed densely defined operator $Q$, the partial isometry $W$ restricts to a unitary map from $(\operatorname{ker} Q)^\perp$ onto $\overline{\operatorname{ran} Q} = (\operatorname{ker} Q^*)^\perp = L^2(a, b)$ intertwining $(Q^* Q)\rvert_{(\operatorname{ker} Q)^\perp}$ with $Q Q^* = H_D^{\mathrm{Dir}}$ (and $L_0 \cong Q^* Q$). Thus $\mu_k(L_0) = \mu_k(H_D^{\mathrm{Dir}})$ for all $k \ge 0$ when $\operatorname{ker} Q = \{0\}$, while $\mu_0(L_0) = 0$ and $\mu_{k+1}(L_0) = \mu_k(H_D^{\mathrm{Dir}})$ for all $k \ge 0$ when $\dim \operatorname{ker} Q = 1$. $\square$

**Lemma 5 (Prufer-angle eigenvalue ratio for nonnegative potentials).**
*For any finite interval $[p, q] \subset \mathbb{R}$ and any nonnegative smooth function $V \in C^\infty([p, q])$, $V \ge 0$, let $0 < \lambda_0 < \lambda_1 < \cdots$ be the Dirichlet eigenvalues of $-\mathrm{d}^2/\mathrm{d}t^2 + V(t)$ on $H_0^1(p, q)$. Then*
$$
\lambda_m \le (m + 1)^2 \lambda_0 \qquad \text{for all } m \ge 0.
\tag{3.15}
$$

*Proof.* The case $m = 0$ is trivial; fix $m \ge 1$ and put $N := m + 1 \ge 2$ and $\kappa_j := \lambda_j^{1/2} > 0$. For any $\kappa > 0$, let $u(t; \kappa)$ solve $-u'' + V u = \kappa^2 u$ on $[p, q]$ with $u(p; \kappa) = 0$, $u'(p; \kappa) = 1$, and define its continuous Prufer angle $\theta(t; \kappa)$ with $\theta(p; \kappa) = 0$ by $\kappa u = R \sin\theta$, $u' = R \cos\theta$ ($R > 0$). Differentiating yields
$$
\theta'(t; \kappa) = \kappa - \frac{V(t)}{\kappa}\sin^2 \theta(t; \kappa).
\tag{3.16}
$$
Since $V \ge 0$, the right-hand side is strictly increasing in $\kappa$ at each $(t, \theta)$ ($\partial_\kappa(\kappa - (V/\kappa)\sin^2\theta) = 1 + (V/\kappa^2)\sin^2\theta \ge 1$), so by standard ODE comparison $\kappa \mapsto \theta(q; \kappa)$ is strictly increasing, and by Sturm oscillation $\theta(q; \kappa_j) = (j + 1)\pi$ for all $j \ge 0$. Set $\theta_*(t) := \theta(t; N \kappa_0)$ and $\varphi(t) := N\,\theta(t; \kappa_0)$, and put $\delta(t) := \theta_*(t) - \varphi(t)$, so $\delta(p) = 0$ and $\varphi(q) = N\pi = (m+1)\pi$. Subtracting $N$ times $(3.16)$ at $\kappa_0$ from $(3.16)$ at $N\kappa_0$ gives
$$
\delta'(t) = -\frac{V(t)}{N\kappa_0}\bigl(\sin^2\theta_* - \sin^2\varphi\bigr) + \frac{V(t)}{N\kappa_0}\Bigl(N^2 \sin^2\theta(t; \kappa_0) - \sin^2\bigl(N\theta(t; \kappa_0)\bigr)\Bigr).
$$
By induction on $N \ge 1$, $\lvert \sin(N\alpha) \rvert \le N \lvert \sin\alpha \rvert$ for all $\alpha \in \mathbb{R}$, so the second term is nonnegative (as $V \ge 0$ and $\kappa_0 > 0$). Writing $\sin^2\theta_* - \sin^2\varphi = b(t)\,\delta(t)$ with $b \in C^0([p, q])$ bounded ($\lvert b \rvert \le 1$, since $\lvert \frac{\mathrm{d}}{\mathrm{d}x}\sin^2 x \rvert = \lvert \sin 2x \rvert \le 1$) and $c(t) := \frac{V(t)}{N\kappa_0} b(t)$, we obtain $\delta' + c\,\delta \ge 0$, hence $\frac{\mathrm{d}}{\mathrm{d}t}\bigl(\exp(\int_p^t c)\,\delta(t)\bigr) \ge 0$ on $[p, q]$. Therefore $\delta(q) \ge 0$, i.e., $\theta(q; N\kappa_0) \ge (m+1)\pi = \theta(q; \kappa_m)$. By strict monotonicity of $\kappa \mapsto \theta(q; \kappa)$, $\kappa_m \le N\kappa_0 = (m+1)\kappa_0$. $\square$

**Lemma 6 (Passage to piecewise-continuous $V_D$, delta branes, and full interval $(a, b)$).**
*For the operator $H_D^{\mathrm{Dir}}$ in Lemma 4, $\mu_m(H_D^{\mathrm{Dir}}) \le (m + 1)^2 \mu_0(H_D^{\mathrm{Dir}})$ for all $m \ge 0$.*

*Proof.* First fix a compact subinterval $[p, q] \subset (a, b)$ with $p, q \notin \mathcal{S}$, and let $q_{[p,q]}$ be the restriction of $q_D$ to $H_0^1(p, q)$ (extended by zero). Extending $V_D\rvert_{[p,q]}$ by $0$ outside $[p, q]$, take a standard nonnegative smooth mollifier $\eta_\varepsilon$ supported in $[-\varepsilon, \varepsilon]$ and put $V_\varepsilon(t) := (V_D * \eta_\varepsilon)(t) + \sum_{t_i \in \mathcal{S} \cap (p,q)} c_i \eta_\varepsilon(t - t_i) \in C^\infty([p, q])$, with $V_\varepsilon \ge 0$. For every $u \in H_0^1(p, q)$ (so $u(p) = 0$) and all $t, s \in [p, q]$, Cauchy--Schwarz gives $\lvert u(t) \rvert \le \sqrt{q - p}\,\lVert u' \rVert_{L^2}$ and $\lvert u(t) - u(s) \rvert \le \sqrt{\lvert t - s \rvert}\,\lVert u' \rVert_{L^2}$, hence $\lvert \lvert u(t) \rvert^2 - \lvert u(s) \rvert^2 \rvert \le 2\sqrt{(q - p)\lvert t - s \rvert}\,\lVert u' \rVert_{L^2}^2$. For $\varepsilon < \min_{t_i \in \mathcal{S} \cap (p,q)} \operatorname{dist}(t_i, \{p, q\})$,
$$
\bigl\lvert q_\varepsilon(u) - q_{[p,q]}(u) \bigr\rvert \le \Bigl((q - p)\lVert V_D * \eta_\varepsilon - V_D \rVert_{L^1(p,q)} + 2\sqrt{(q - p)\varepsilon} \sum_{t_i \in \mathcal{S} \cap (p,q)} c_i\Bigr)\lVert u' \rVert_{L^2}^2 =: \delta_\varepsilon \lVert u' \rVert_{L^2}^2,
$$
where $q_\varepsilon(u) := \int_p^q (\lvert u' \rvert^2 + V_\varepsilon \lvert u \rvert^2)\,\mathrm{d}t$ and $\delta_\varepsilon \to 0$ as $\varepsilon \downarrow 0$ (since $V_D \in L^1(p, q)$ and $\mathcal{S} \cap (p, q)$ is finite). Since $\lVert u' \rVert_{L^2}^2 \le q_{[p,q]}(u)$, we have $(1 - \delta_\varepsilon) q_{[p,q]}(u) \le q_\varepsilon(u) \le (1 + \delta_\varepsilon) q_{[p,q]}(u)$ for all $u \in H_0^1(p, q)$. By min-max, $\lambda_m(q_\varepsilon) \to \lambda_m(q_{[p,q]})$ as $\varepsilon \downarrow 0$, so Lemma 5 gives $\lambda_m(q_{[p,q]}) \le (m + 1)^2 \lambda_0(q_{[p,q]})$.

Next, choose an exhaustion $[p_j, q_j] \subset (a, b)$ with $p_j, q_j \notin \mathcal{S}$, $p_j \downarrow a$, and $q_j \uparrow b$. Clearly $\mu_m(H_D^{\mathrm{Dir}}) \le \lambda_m(q_{[p_j, q_j]})$. Conversely, since $C_c^\infty(a, b)$ is a form core for $H_D^{\mathrm{Dir}}$ (Lemma 4(2)), any $(m+1)$-dimensional subspace $V \subset \operatorname{dom}(Q^*)$ can be approximated arbitrarily closely in the $Q^*$ graph norm by an $(m+1)$-dimensional subspace of $C_c^\infty(a, b)$, which lies in $H_0^1(p_j, q_j)$ for sufficiently large $j$. Hence $\lambda_m(q_{[p_j, q_j]}) \downarrow \mu_m(H_D^{\mathrm{Dir}})$ for every $m \ge 0$, and passing to the limit $j \to \infty$ gives $\mu_m(H_D^{\mathrm{Dir}}) \le (m + 1)^2 \mu_0(H_D^{\mathrm{Dir}})$. $\square$

*Proof of Theorem 2 (completion).*
(a) is proved in Lemma 3. For (b) and (c), when $n \ge 2$ observe that every $\psi \in \operatorname{dom}(\mathcal{E})$ satisfies $\psi(\cdot, \theta) \in \mathcal{E}_0^{\max}$ for a.e. $\theta \in Y$ (by Fubini and the ACL characterization of $H^1_{\mathrm{loc}}$); dropping $g^{ij}\partial_i\psi\partial_j\psi \ge 0$ and integrating against $\rho(\theta)\,\mathrm{d}\theta$ yields $\mathcal{E}(\psi) \ge \int_Y \rho(\theta) \int_a^b \lvert \partial_t \psi \rvert^2 \mu\,\mathrm{d}t\,\mathrm{d}\theta \ge \mu_0(L_0)\lVert \psi \rVert_m^2$, so $\mu_0(\Delta_f) \ge \mu_0(L_0)$. Conversely, embedding $Y$-independent functions $\psi(t) \in \mathcal{E}_0^{\max}$ into $\operatorname{dom}(\mathcal{E})$ preserves $\mathcal{E}$ and $\lVert \cdot \rVert_m$ (as $\int_Y \rho = 1$), giving $\mu_k(\Delta_f) \le \mu_k(L_0)$ for all $k \ge 0$; in particular $\mu_0(\Delta_f) = \mu_0(L_0)$ (and for $n = 1$, $\Delta_f = L_0$ identically). If $\int_a^b \mu = \infty$, Lemmas 4(3) and 6 yield $\mu_k(\Delta_f) \le \mu_k(L_0) = \mu_k(H_D^{\mathrm{Dir}}) \le (k+1)^2 \mu_0(H_D^{\mathrm{Dir}}) = (k+1)^2 \mu_0(L_0) = (k+1)^2 \mu_0(\Delta_f)$, proving $(3.4)$. If $\int_a^b \mu < \infty$, then $\psi \equiv 1$ gives $\mu_0(\Delta_f) = \mu_0(L_0) = 0$, and Lemmas 4(3) and 6 yield $\mu_k(L_0) = \mu_{k-1}(H_D^{\mathrm{Dir}}) \le k^2 \mu_0(H_D^{\mathrm{Dir}}) = k^2 \mu_1(L_0)$ for all $k \ge 1$. *(Note: in the finite-volume case with $n \ge 2$, directional REC $\tilde T_{tt} \ge 0$ does not constrain the transverse curvature of $Y$, so a dumbbell fiber $Y$ on a product $[0, L] \times Y$ can have $\mu_1(\Delta_f) = \lambda_1(Y) \ll \lambda_2(Y)$; hence (c) applies to $L_0$ and not to arbitrary $Y$-excited modes.)*

For (d), assume $L = b - a < \infty$ and $U(a^+) = 0$ (the case $U(b^-) = 0$ is symmetric). Fix $t_0 \in (a, b)$; by convexity of $U$, $U(t) \le \frac{U(t_0)}{t_0 - a}(t - a)$ for $t \in (a, t_0]$, so $\mu(t) = U(t)^{-(d-1)} \ge c(t - a)^{-(d-1)}$ is non-integrable near $a$ (as $d - 1 \ge 2$), giving $\int_a^b \mu = \infty$. Also $0 = U(a^+) \ge U(t) - U'(t^-)(t - a)$ for all $t \in (a, b)$, so $U'(t^-)/U(t) \ge (t - a)^{-1}$ and hence $\lvert F'(t^-) \rvert \ge \frac{d-1}{2(t-a)}$. By $(3.7)$, $V_D(t) \ge \frac{d-3}{d-1}(F')^2 \ge \frac{(d-1)(d-3)}{4(t-a)^2} = \frac{\nu^2 - 1/4}{(t-a)^2}$ with $\nu := (d-2)/2 \ge 1/2$. On the common core $C_c^\infty(a, b)$, $q_D(w) \ge \int_a^b (\lvert w' \rvert^2 + \frac{\nu^2 - 1/4}{(t-a)^2}\lvert w \rvert^2)\,\mathrm{d}t$, whose Friedrichs extension on $(a, a+L)$ is the standard Bessel operator with exact eigenvalues $(j_{\nu, k+1}/L)^2$ ($k = 0, 1, 2, \dots$; eigenfunctions $\sqrt{t-a}\,J_\nu(j_{\nu, k+1}(t-a)/L)$). Min-max and $\mu_k(L_0) = \mu_k(H_D^{\mathrm{Dir}})$, $\mu_0(\Delta_f) = \mu_0(L_0)$ give $(3.5)$. $\square$

*(Dead-end remark on non-factorized density: if $w(t, \theta) > 0$ satisfies $w_{tt} \ge 0$ with nontrivial $\theta$-dependence, the fiber average $\mu(t) = \int_Y w(t, \theta)^{-(d-1)}\,\mathrm{d}\theta$ need **not** have $\mu^{-1/(d-1)}$ convex; for example, at $d = 4$ with two equal points $w_1 = 1 + t$ and $w_2 = 1 - t$ on $(-1, 1)$, $U(t) = ((1+t)^{-3} + (1-t)^{-3})^{-1/3}$ satisfies $U''(1/2) < 0$, verified in `verify.py` check `T2_counterex_fiber_concave`.)*

### 3.3. Six Analytic Examples Testing Every Hypothesis of Theorem 2

All formulas and inequalities below are verified in `verify.py` (Section 2):

1. **Exact saturation: $d = 3$, $n = 1$ $\mathrm{AdS}_4$ hard wall.** Take $I = (0, L)$ with $\mathrm{d}s_4^2 = t^{-2}(\eta_3 + \mathrm{d}t^2)$, so $U(t) = t$, $\mu(t) = t^{-2}$, $F'(t) = -1/t$, and $V_D(t) \equiv 0$, with physical Neumann boundary condition $\psi'(L) = 0$. Then $H_D^{\mathrm{Dir}} = -\mathrm{d}^2/\mathrm{d}t^2$ on $H_0^1(0, L)$ has exact eigenvalues $m_k^2 = ((k+1)\pi/L)^2$, and $L_0 \psi_k = -t^2(t^{-2}\psi_k')' = m_k^2 \psi_k$ is solved by $\psi_k(t) = \sin(m_k t) - m_k t \cos(m_k t) \in \mathcal{E}_0^{\max}$ with $\psi_k'(L) = m_k^2 L \sin((k+1)\pi) = 0$. Thus $m_k = (k+1) m_0$ holds with **exact equality** for all $k \ge 0$, saturating both $(3.4)$ and $(3.5)$ simultaneously.

2. **Necessity of $\tau_i \ge 0$ in the interior: asymmetric two-brane $\mathrm{AdS}_5$ slice.** Take $d = 4$, $n = 1$, $D = 5$, and fix $t_1 \ge 1$, $M := 1 + t_1 \ge 2$, $I = (0, 2M - 1)$, with
   $$
   U(t) = e^{-A(t)} = \begin{cases} 1 + t, & t \in (0, M - 1], \\ 2M - 1 - t, & t \in [M - 1, 2M - 1), \end{cases} \qquad \mu(t) = U(t)^{-3}.
   \tag{3.17}
   $$
   Both pieces are exact unit-radius $\mathrm{AdS}_5$ ($R_{MN} = -4\tilde G_{MN}$, $\Lambda_5 = -6$), with a standard positive-tension UV brane at $t = 0$ ($\kappa_5^2 \tau_0 = +6$ on the $\mathbb{Z}_2$ orbifold), a single negative-tension IR brane at $t_1 = M - 1$ ($\kappa_5^2 \tau_1 = -6$, since $c_1 = -\frac{3}{2M} - \frac{3}{2M} = -\frac{3}{M}$ and $e^{A(t_1)} = 1/M$), and a conformal $\mathrm{AdS}_5$ boundary at $t = 2M - 1$ (inspired by `[GRS00]` Eqs. (1)--(2), replacing the flat region $z > z_c$ by a second $\mathrm{AdS}_5$ throat so that $m_0 > 0$ is an isolated gap rather than a resonance in $[0, \infty)$). Clearly $\int_0^{2M-1} \mu = \infty$. The continuous trial function $\psi(t) = 1$ on $(0, M-1]$ and $\psi(t) = ((2M-1-t)/M)^4$ on $[M-1, 2M-1)$ lies in $\mathcal{E}_0^{\max}$ and gives the exact Rayleigh quotient
   $$
   m_0^2 \le \frac{\int_0^{2M-1} \mu (\psi')^2\,\mathrm{d}t}{\int_0^{2M-1} \mu \psi^2\,\mathrm{d}t} = \frac{4/M^4}{(M^2 - 1)/(2M^2) + 1/(6M^2)} = \frac{24}{M^2(3M^2 - 2)}.
   \tag{3.18}
   $$
   Meanwhile $V_D(t) = \frac{3}{4} U(t)^{-2} > 0$ on $(0, 2M-1) \setminus \{t_1\}$, and since $t_1$ is strictly interior, the endpoint analysis of Lemma 4(2) still applies near $0$ and $2M - 1$, giving $Q Q^*$ with form domain $\subset H_0^1(0, 2M-1)$ and form $q_D(w) = \int_0^{2M-1}(\lvert w' \rvert^2 + V_D \lvert w \rvert^2)\,\mathrm{d}t - \frac{3}{M}\lvert w(t_1) \rvert^2$. Restricting to the codimension-$1$ closed subspace $\{w : w(t_1) = 0\}$ eliminates the negative delta term and yields $m_1^2 = \mu_1(Q Q^*) \ge \min\{\frac{\pi^2}{(M-1)^2}, \frac{\pi^2}{M^2}\} = \frac{\pi^2}{M^2}$. Hence
   $$
   \frac{m_1}{m_0} \ge \pi \sqrt{\frac{3M^2 - 2}{24}} \longrightarrow \infty \qquad (M \to \infty),
   \tag{3.19}
   $$
   already violating $m_1 \le 2 m_0$ for $M = 2$ ($t_1 = 1$), since $\frac{10}{24}(3.14)^2 = 4.10816\ldots > 4$.

3. **Necessity of the physical Neumann condition at a regular finite endpoint: artificial Dirichlet wall.** Take $d = 4$, $D = 5$, $I = (0, L)$ ($L > 0$, $S := 1 + L$), $U(t) = 1 + t$, $\mu(t) = (1+t)^{-3}$, with Neumann BC at $t = 0$ and artificial Dirichlet BC $\psi(L) = 0$ (restricting $\mathcal{E}_0^{\max}$). Here $\operatorname{ker} Q = \{0\}$, and the test function $\psi(t) = 1 - ((1+t)/S)^4$ gives $m_0^2 \le \frac{24(S^2+1)}{(S-1)^2(S+1)^2(3S^2+1)} < \frac{16}{L^2 S^2}$ (since $16(S+1)^2(3S^2+1) - 24 S^2(S^2+1) = 24 S^4 + 96 S^3 + 40 S^2 + 32 S + 16 > 0$). In the dual operator $Q Q^*$, $\operatorname{dom}(Q^*) = \{w \in H^1(0, L) : w(0) = 0\}$, and rearranging $(3.12)$ gives the form $\int_0^L \lvert Q^* w \rvert^2\,\mathrm{d}t = \int_0^L(\lvert w' \rvert^2 + \frac{3}{4(1+t)^2}\lvert w \rvert^2)\,\mathrm{d}t + F'(L)\lvert w(L) \rvert^2$, where the boundary term $F'(L)\lvert w(L) \rvert^2 = -\frac{3}{2S}\lvert w(L) \rvert^2 < 0$ is negative and creates the light mode; imposing the single constraint $w(L) = 0$ eliminates it and yields $m_1^2 \ge \pi^2/L^2$, so $m_1/m_0 > \frac{\pi}{4}(1 + L) \to \infty$ (already $> 2$ for $L \ge 2$).

4. **Necessity of two-derivative kinetic term: linear dilaton with induced DGP term.** On $I = (0, \infty)$ with $d = 4$, $D = 5$, $\mu(t) = e^{2Qt}$ ($Q > 0$, so $U(t) = e^{-2Qt/3}$ satisfies $U''/U = \frac{4}{9} Q^2 > 0$, bulk REC holds everywhere) and modified weight $\mathrm{d}\tilde m = (e^{2Qt} + \gamma\,\delta(t))\,\mathrm{d}t$ with $\gamma > 1/Q$ (`[DGP00]` Eq. (1)), the unitary shift $\Psi = e^{Qt}\psi$ shows $\sigma_{\mathrm{ess}} = [Q^2, \infty)$. For $m^2 < Q^2$, the unique decaying bulk solution is $\psi(t) = e^{-\alpha t}$ with $\alpha = Q + \sqrt{Q^2 - m^2} > Q$, and the boundary condition $-\psi'(0^+) = m^2 \gamma \psi(0)$ yields $\alpha = 2Q - 1/\gamma > Q$ (unique iff $\gamma > 1/Q$) and
   $$
   m_0^2 = \frac{2Q\gamma - 1}{\gamma^2} = Q^2 - \Bigl(Q - \frac{1}{\gamma}\Bigr)^2 < Q^2, \qquad m_1 = \bigl(\inf \sigma_{\mathrm{ess}}\bigr)^{1/2} = Q, \qquad \frac{m_1}{m_0} = \frac{Q\gamma}{\sqrt{2Q\gamma - 1}} \longrightarrow \infty
   \tag{3.20}
   $$
   as $\gamma \to \infty$. (Even when a localized DGP term is added at $t = 0$, the required exponential bulk growth $\mu = e^{2Qt}$ still needs a negative-tension source at $t = 0$ upon $\mathbb{Z}_2$ reflection, and has $Q > 0$ linear-dilaton asymptotics; on a flat bulk $Q = 0$, Theorem 1 forces $\inf \sigma_{\mathrm{ess}} = 0$.)

5. **Necessity of $\Lambda_d = 0$: $\mathrm{AdS}_4$ Karch--Randall slicing.** For unit-radius $\mathrm{AdS}_4$ slices in $\mathrm{AdS}_5$ ($\Lambda_4 = -3$, $d = 4$, $D = 5$), $\mathrm{d}s_5^2 = \cosh^2 z\,\mathrm{d}s_{\mathrm{AdS}_4}^2 + \mathrm{d}z^2 = \sin^{-2} t\,(\mathrm{d}s_{\mathrm{AdS}_4}^2 + \mathrm{d}t^2)$ with $t \in (0, \pi)$ (`[BL18]` Secs. 2 and 7). Thus $U(t) = \sin t$ is strictly **concave** ($U''/U = -1 = \Lambda_4/(d-1) < 0$), and $(3.7)$ gives $V_D(t) = \frac{3}{4\sin^2 t} - \frac{9}{4}$, whose negative minimum supports an arbitrarily light isolated spin-2 mode $m_0 \ll m_1$ in the Karch--Randall and Bachas--Lavdas constructions (`[BL18]`).

6. **Top-down 11D confining example with $m_0 > 0$: Witten's $\mathrm{AdS}_7$ soliton $\times S^4$.** In Witten's smooth double-Wick-rotated $\mathrm{AdS}_7$ soliton $\times S^4$ (`[Wit98]` Eq. (4.6); units with $L_{\mathrm{AdS}_7} = 2 L_{S^4} = 1$ and soliton tip at $r = 1$, $r \in [1, \infty)$, $\theta \sim \theta + \frac{2\pi}{3}$),
   $$
   \mathrm{d}s_{11}^2 = r^2 \eta_{\mu\nu}\,\mathrm{d}x^\mu \mathrm{d}x^\nu + \frac{\mathrm{d}r^2}{r^2(1 - r^{-6})} + r^2(1 - r^{-6})\,\mathrm{d}\theta^2 + r^2\,\mathrm{d}\psi^2 + \tfrac{1}{4}\mathrm{d}\Omega_4^2.
   \tag{3.21}
   $$
   Here $d = 4$, $n = 7$, $D = 11$, $e^{2A} = r^2$, and $Y = S^1_\theta \times S^1_\psi \times S^4$. Setting $u := 1/r \in (0, 1)$, the optical radial coordinate satisfies $\mathrm{d}t = \mathrm{d}u / \sqrt{1 - u^6}$ on $(0, t_{\mathrm{tip}})$, with finite optical length (via $v = u^6$)
   $$
   t_{\mathrm{tip}} = \int_0^1 \frac{\mathrm{d}u}{\sqrt{1 - u^6}} = \tfrac{1}{6} B\bigl(\tfrac{1}{6}, \tfrac{1}{2}\bigr) = \frac{\sqrt{\pi}\,\Gamma(1/6)}{6\,\Gamma(2/3)} \in (1.214325323,\; 1.214325325).
   \tag{3.22}
   $$
   The optical fiber volume density is $v(u) \propto u^4 \sqrt{1 - u^6}$, and $e^{9A} = u^{-9}$, so (normalizing $\mu$ by a constant) $\mu(u) = u^{-5}\sqrt{1 - u^6}$. Direct differentiation ($\frac{\mathrm{d}}{\mathrm{d}t} = \sqrt{1 - u^6}\frac{\mathrm{d}}{\mathrm{d}u}$) gives
   $$
   \frac{U''}{U} = \frac{2(8 u^{12} + 5 u^6 + 5)}{9 u^2(1 - u^6)} > 0, \qquad V_D(u) = \frac{3(4 u^{12} + 5)}{4 u^2(1 - u^6)} > 0 \qquad (u \in (0, 1)).
   \tag{3.23}
   $$
   Near $u = 1$ (tip $t = t_{\mathrm{tip}}$), $1 - u^6 \sim 9(t_{\mathrm{tip}} - t)^2$ so $\mu \sim 3(t_{\mathrm{tip}} - t)$ (smooth codimension-$2$ shrinking $S^1_\theta$ cap); near $u = 0$ (UV boundary $t = 0$), $\mu \sim t^{-5}$ so $\int_0^{t_{\mathrm{tip}}} \mu = \infty$. Because $V_D(u) \to +\infty$ at both endpoints, the spectrum is purely discrete. Since $t(u) = \int_0^u (1 - s^6)^{-1/2}\,\mathrm{d}s \ge u$ and $V_D(u) - \frac{15}{4 u^2} = \frac{3 u^4(4 u^6 + 5)}{4(1 - u^6)} > 0$, we have $V_D(t) \ge \frac{15}{4 t^2} = \frac{2^2 - 1/4}{t^2}$ on $(0, t_{\mathrm{tip}})$, so $m_0(\Delta_f) \ge j_{2, 1}/t_{\mathrm{tip}}$. Conversely, the radial trial function $\psi(u) = u^6(1 - \frac{1}{2} u^6) \in \mathcal{E}_0^{\max}$ gives exact integrals $\int_0^1 u^{-5}(1 - u^6)(\psi_u)^2\,\mathrm{d}u = \frac{3}{2}$ and $\int_0^1 u^{-5}\psi^2\,\mathrm{d}u = \frac{37}{560}$, so $m_0(\Delta_f) \le \sqrt{840/37}$. Certified ball arithmetic (`verify.py`, showing $J_2(x) > 0$ on $(0, 5.1356]$ and $J_2(5.1357) < 0$, so $j_{2,1} > 5.1356$) combined with Theorem 2(b) gives the rigorous enclosure
   $$
   4.2291 < m_0(\Delta_f) < 4.7648, \qquad m_1(\Delta_f) \le 2\,m_0(\Delta_f) < 9.5295.
   \tag{3.24}
   $$
   (Exploratory finite-difference discretization of $(3.21)$ gives $m_0 \approx 4.7007$ and $m_1/m_0 \approx 1.586 < 2$.) Physically, $(3.21)$ achieves $m_0 > 0$ with exact $\mathbb{R}^{1,3}$ slices, yet it is **not** a realization of 4D massive gravity in asymptotically Minkowski space: $M_{\mathrm{Pl},4} = \infty$, the 11D UV asymptotics are $\mathrm{AdS}_7 \times S^4$ (holographically dual to a confining 4D non-gravitational gauge theory on $\mathbb{R}^{1,3}$, `[Wit98]` Sec. 4), and the spin-2 spectrum is a tightly packed glueball tower obeying $m_1 \le 2 m_0$.

---

## 4. Theorem 3: Sharp Non-Symmetric Hersch--Yamabe Bound for Conformal Transverse $\mathbb{R}^k$ ($k \ge 3$)

Theorem 2 removes the $\sup \lvert \mathrm{d}A \rvert$ restriction and covers optically incomplete backgrounds, but assumes cohomogeneity-1 / factorized fiber density and REC. For a broad family of multi-center, non-symmetric BPS-brane warped geometries---and for arbitrary localized DGP-type kinetic measures supported on a conformally flat transverse space---we can remove **both** symmetry **and** REC/superharmonicity completely, obtaining an even sharper ratio bound via stereographic projection to $S^k$, the conformal Yamabe energy, and Hersch's Mobius renormalization.

### 4.1. Motivation: Standard Brane-Type Spin-2 Operators

For standard Type II $\mathrm{D}p$-branes ($p \in \{3, 4, 5, 6\}$, $k = 9 - p \in \{6, 5, 4, 3\}$), the 10D Einstein-frame metric on $\mathbb{R}^{1,3} \times T^{p-3} \times \mathbb{R}^k$ is
$$
\mathrm{d}s_{10,E}^2 = H(x)^{-(7-p)/8}\bigl(\eta_{\mu\nu}\,\mathrm{d}x^\mu \mathrm{d}x^\nu + \mathrm{d}s_{T^{p-3}}^2\bigr) + H(x)^{(p+1)/8}\,\mathrm{d}s_{\mathbb{R}^k}^2,
\tag{4.1}
$$
so $e^{2A} = H^{-(7-p)/8}$, the optical metric is $g = \mathrm{d}s_{T^{p-3}}^2 + H\,\mathrm{d}s_{\mathbb{R}^k}^2$, $e^{8A} = H^{-(7-p)/2}$, and $\mathrm{dvol}_g = H^{k/2}\,\mathrm{dvol}_T\,\mathrm{d}x = H^{(9-p)/2}\,\mathrm{dvol}_T\,\mathrm{d}x$. Thus $\mathrm{d}m = H(x)\,\mathrm{dvol}_T\,\mathrm{d}x$, while along $\mathbb{R}^k$ the kinetic density is $e^{8A} \sqrt{\det g}\,g^{ij} = H \cdot H^{-1}\delta^{ij} = \delta^{ij}$. Exactly the same cancellation gives $\mathrm{d}m = H(x)\,\mathrm{dvol}_Y\,\mathrm{d}x$ and Euclidean kinetic density $\delta^{ij}$ on $\mathbb{R}^k$ for Type II $\mathrm{NS}5$-branes ($k = 4$, $Y = T^2$, $e^{2A} = H^{-1/4}$, $\hat g_{\mathbb{R}^4} = H^{3/4}\delta$), 11D $\mathrm{M}5$-branes ($k = 5$, $Y = T^2$, $e^{2A} = H^{-1/3}$, $\hat g_{\mathbb{R}^5} = H^{2/3}\delta$), and intersecting $1/4$-BPS $\mathrm{D}4$--$\mathrm{NS}5$ systems ($k = 3$, $Y = T^3$, $e^{2A} = H_4^{-3/8} H_5^{-1/4}$, $g = H_5\,\mathrm{d}y_4^2 + H_4\,\mathrm{d}s_{T^2}^2 + H_4 H_5\,\mathrm{d}s_{\mathbb{R}^3}^2$, giving $W(x) = H_4(x) H_5(x)$). (All exponent cancellations and the near-horizon UV scalings quoted in Remark 1(2) are checked in `verify.py`, Section 3.) Allowing an arbitrary additional fiber-averaged nonnegative induced 4D Einstein--Hilbert measure $\nu_{\mathrm{ind}}$ on $\mathbb{R}^k$, the $Y$-independent spin-2 sector satisfies $-\Delta_{\mathbb{R}^k} u = m^2 u\,\mathrm{d}\nu$ with $\mathrm{d}\nu = W(x)\,\mathrm{d}x + \mathrm{d}\nu_{\mathrm{ind}}$ (and for the full operator on $D \times Y$, by Fubini, $m_0(\Delta_f) = m_0(\nu)$ and $m_1(\Delta_f) \le m_1(\nu)$).

### 4.2. Statement and Proof

Let $k \ge 3$, let $D \subseteq \mathbb{R}^k$ be a nonempty open set, and let $\nu$ be a nonzero nonnegative Radon measure on $D$ (finite on compact subsets of $D$). Let $\dot H_0^1(D)$ denote the completion of $C_c^\infty(D)$ with respect to the homogeneous Dirichlet norm $\lVert u \rVert_{\dot H^1} := \bigl(\int_D \lvert \nabla u \rvert^2\,\mathrm{d}x\bigr)^{1/2}$. By the Sobolev inequality (valid for $k \ge 3$), $\dot H_0^1(D)$ embeds continuously into $L^{2^*}(D)$ with $2^* = \frac{2k}{k-2}$. Define the first two variational spin-2 eigenvalues (relative to $\nu$):
$$
\mu_0(\nu) := \inf\Bigl\{\frac{\int_D \lvert \nabla u \rvert^2\,\mathrm{d}x}{\int_D \lvert u \rvert^2\,\mathrm{d}\nu} : u \in C_c^\infty(D),\; \int_D \lvert u \rvert^2\,\mathrm{d}\nu > 0\Bigr\}.
\tag{4.2}
$$
If $\mu_0(\nu) > 0$, then $\int_D \lvert u \rvert^2\,\mathrm{d}\nu \le \mu_0(\nu)^{-1} \int_D \lvert \nabla u \rvert^2\,\mathrm{d}x$ for all $u \in C_c^\infty(D)$, so the inclusion extends to a bounded linear operator $\mathcal{I} : \dot H_0^1(D) \to L^2(D, \nu)$ with $\lVert \mathcal{I} \rVert^2 = \mu_0(\nu)^{-1}$ (note: this holds automatically for every $\mathrm{d}\nu = W\,\mathrm{d}x$ with $0 \le W \in L^{k/2}(D)$ by Holder + Sobolev, and for codimension-$1$ smooth hypersurface DGP measures by the trace theorem). Put $B := \mathcal{I}^* \mathcal{I}$, a nonzero bounded nonnegative self-adjoint operator on $\dot H_0^1(D)$, and set
$$
\lambda_0(B) := \sup_{u \neq 0} \frac{\langle u, Bu \rangle_{\dot H^1}}{\lVert u \rVert_{\dot H^1}^2} = \frac{1}{\mu_0(\nu)}, \qquad \lambda_1(B) := \inf_{\substack{W \subset \dot H_0^1(D) \\ \operatorname{codim} W = 1}}\;\sup_{u \in W \setminus \{0\}} \frac{\langle u, Bu \rangle_{\dot H^1}}{\lVert u \rVert_{\dot H^1}^2} =: \frac{1}{\mu_1(\nu)},
\tag{4.3}
$$
with $m_j := \mu_j(\nu)^{1/2}$ ($j = 0, 1$). (When $\mathrm{d}\nu = W\,\mathrm{d}x$ with $W > 0$ a.e., $\mu_0(\nu), \mu_1(\nu)$ coincide with the usual min-max values of the Friedrichs operator $-W^{-1}\Delta_D$ on $L^2(D, W\,\mathrm{d}x)$; for general $\nu$ with possible vanishing regions, $(4.3)$ equals the min-max values of the generalized operator $(\mathcal{I}\mathcal{I}^*)^{-1}$ on $(\operatorname{ker}\mathcal{I}^*)^\perp \subset L^2(D, \nu)$.)

**Theorem 3 (Sharp Hersch--Yamabe spin-2 ratio bound).**
*Let $k \ge 3$, $D \subseteq \mathbb{R}^k$ nonempty and open, and $\nu$ a nonzero nonnegative Radon measure on $D$ with **no** symmetry, REC, or superharmonicity assumptions. If $m_0 = \mu_0(\nu)^{1/2} > 0$, then $\mu_1(\nu) < \infty$ and*
$$
\frac{m_1}{m_0} \le \sqrt{\frac{k + 2}{k - 2}},
\tag{4.4}
$$
*giving $m_1/m_0 \le \sqrt{2}$ ($k=6$), $\sqrt{7/3}$ ($k=5$), $\sqrt{3}$ ($k=4$), and $\sqrt{5}$ ($k=3$). Furthermore:*
1. *(Automatic maximal domain at infinite warped volume.) If $D = \mathbb{R}^k$ (or $\mathbb{R}^k \setminus Z$ with $\operatorname{Cap}_2(Z) = 0$, e.g., finitely many excised brane points), $\nu(D) = \infty$, and $m_0 > 0$, then $\dot H_0^1(D) = \{u \in H^1_{\mathrm{loc}}(\mathbb{R}^k) \cap L^2(\mathbb{R}^k, \nu) : \nabla u \in L^2(\mathbb{R}^k)\}$, so $(4.4)$ applies to the unrestricted maximal/Cheeger domain with no boundary condition at infinity.*
2. *(Full warped product.) On $D \times Y$ with compact $Y$ and spin-2 energy $\mathcal{E}(\psi) = \int_{D \times Y}(\lvert \nabla_x \psi \rvert^2 + \mathcal{A}_{ab}(x, y)\partial_a \psi \partial_b \psi)\,\mathrm{d}y\,\mathrm{d}x$ ($\mathcal{A} \ge 0$, $\operatorname{vol}(Y) = 1$) relative to $\mathrm{d}\nu(x)\,\mathrm{d}y$, $m_0(\Delta_f) > 0$ implies $m_1(\Delta_f)/m_0(\Delta_f) \le \sqrt{(k+2)/(k-2)}$.*
3. *(Exact sharpness.) For $D = \mathbb{R}^k$ and $\mathrm{d}\nu = W_*(x)\,\mathrm{d}x$ with $W_*(x) := 4(1 + \lvert x \rvert^2)^{-2}$, one has $\mu_0 = \frac{1}{4} k(k - 2)$ and $\mu_1 = \frac{1}{4} k(k + 2)$ (with $\nu(\mathbb{R}^k) = \infty$ for every $k \ge 4$, and $\nu(\mathbb{R}^3) = 4\pi^2 < \infty$), saturating $(4.4)$ identically. At $k = 6$, $-\Delta_{\mathbb{R}^6} W_*(x) = 96(1 + \lvert x \rvert^2)^{-4} > 0$ everywhere (globally superharmonic, zero O3-planes), and $(4.1)$ with $H = W_*$ is smooth at $r = 0$ and asymptotically $\mathrm{AdS}_5 \times S^5$ of radius $\sqrt{2}$ as $r \to \infty$.*

*Proof.*
First note $\nu$ is **non-atomic**: for any $x_0 \in D$, pick radial $\eta_\varepsilon \in C_c^\infty(B_{2\varepsilon}(x_0)) \subset C_c^\infty(D)$ with $\eta_\varepsilon \equiv 1$ on $B_\varepsilon(x_0)$, $0 \le \eta_\varepsilon \le 1$, and $\lvert \nabla \eta_\varepsilon \rvert \le 2/\varepsilon$. Then $\nu(\{x_0\}) \le \int_D \eta_\varepsilon^2\,\mathrm{d}\nu \le \mu_0(\nu)^{-1} \int \lvert \nabla \eta_\varepsilon \rvert^2\,\mathrm{d}x \le C \varepsilon^{k-2} \to 0$ as $\varepsilon \downarrow 0$ (as $k \ge 3$). Since $\nu$ is nonzero and non-atomic, $\operatorname{dim} \mathcal{I}(\dot H_0^1(D)) = \infty$ (there exist arbitrarily many pairwise disjoint balls in $D$ of positive $\nu$-measure), so $\lambda_1(B) > 0$, i.e., $\mu_1(\nu) < \infty$.

If $\mu_0(\nu) = \mu_1(\nu)$, then $m_1/m_0 = 1 < \sqrt{(k+2)/(k-2)}$ holds trivially. Assume therefore that $0 < \mu_0(\nu) < \mu_1(\nu)$, i.e., $\lambda_0(B) > \lambda_1(B) \ge \sup \sigma_{\mathrm{ess}}(B)$. Then $\lambda_0(B)$ is an isolated eigenvalue of the self-adjoint operator $B$, so there exists a real-valued $u_0 \in \dot H_0^1(D)$ with $B u_0 = \lambda_0(B) u_0$, normalized by $\lVert \mathcal{I} u_0 \rVert_{L^2(D, \nu)} = 1$ and $\lVert u_0 \rVert_{\dot H^1}^2 = \mu_0(\nu)$.

*Step 1: Stereographic projection and conformal Yamabe energy.* Let $\sigma : \mathbb{R}^k \to S^k \setminus \{N\}$ ($N = (0, \dots, 0, 1) \in \mathbb{R}^{k+1}$) be inverse stereographic projection,
$$
\sigma(x) := \Bigl(\frac{2x}{1 + \lvert x \rvert^2},\; \frac{\lvert x \rvert^2 - 1}{1 + \lvert x \rvert^2}\Bigr), \qquad \sigma^* g_{S^k} = \Omega(x)^2 g_{\mathbb{R}^k}, \qquad \Omega(x) := \frac{2}{1 + \lvert x \rvert^2}.
\tag{4.5}
$$
Recall the conformal Yamabe energy identity on any $k$-dimensional Riemannian manifold $(M, g_0)$ ($k \ge 3$): if $g_1 = J^2 g_0$ ($J > 0$ smooth), $c_k := \frac{k-2}{4(k-1)}$, and $u = J^{(k-2)/2} v$ ($u \in C_c^\infty(M)$), then writing $a := \frac{k-2}{2}$ and integrating $a J^{2a-1} \langle \nabla_0 J, \nabla_0(v^2) \rangle_0$ by parts gives
$$
\int_M \bigl(\lvert \nabla_0 u \rvert_0^2 + c_k R(g_0) u^2\bigr)\,\mathrm{dvol}_{g_0} = \int_M \Bigl(J^{2a}\lvert \nabla_0 v \rvert_0^2 + \bigl(-J^a \Delta_0^{\mathrm{geom}}(J^a) + c_k R(g_0) J^{2a}\bigr) v^2\Bigr)\,\mathrm{dvol}_{g_0} = \int_M \bigl(\lvert \nabla_1 v \rvert_1^2 + c_k R(g_1) v^2\bigr)\,\mathrm{dvol}_{g_1},
\tag{4.6}
$$
using the scalar-curvature transformation $c_k R(g_1) J^k = -J^a \Delta_0^{\mathrm{geom}}(J^a) + c_k R(g_0) J^{2a}$, $J^{k-2}\lvert \nabla_0 v \rvert_0^2 = J^k \lvert \nabla_1 v \rvert_1^2$, and $\mathrm{dvol}_{g_1} = J^k\,\mathrm{dvol}_{g_0}$ (verified in `verify.py`, checks `T3_Yamabe_IBP` and `T3_Yamabe_scalar_curv`). On $S^k$, $R(g_{S^k}) = k(k-1)$, so $c_k R(g_{S^k}) = \frac{1}{4} k(k-2)$. Applying $(4.6)$ first to $(D, g_{\mathbb{R}^k})$ and $g_1 = \Omega^2 g_{\mathbb{R}^k} = \sigma^* g_{S^k}$ (with $R(g_{\mathbb{R}^k}) = 0$) shows that the map $u \mapsto \phi$ defined by $\phi(\sigma(x)) := \Omega(x)^{-(k-2)/2} u(x)$ extends to a unitary isomorphism from $\dot H_0^1(D)$ onto $H_0^1(\sigma(D)) \subset H^1(S^k)$ (the closure of $C_c^\infty(\sigma(D))$ in $H^1(S^k)$) satisfying
$$
\int_D \lvert \nabla u \rvert^2\,\mathrm{d}x = Q_{S^k}(\phi) := \int_{S^k} \Bigl(\lvert \nabla_{S^k} \phi \rvert_{S^k}^2 + \frac{k(k-2)}{4}\,\phi^2\Bigr)\,\mathrm{dvol}_{S^k}.
\tag{4.7}
$$
Since $k \ge 3$, $Q_{S^k}(\phi)^{1/2}$ is equivalent to the standard $H^1(S^k)$ norm. Let $\phi_0 \in H_0^1(\sigma(D))$ correspond to $u_0$, so $Q_{S^k}(\phi_0) = \mu_0(\nu)$.

*Step 2: Hersch's Mobius balancing.* Define the Borel probability measure $\pi_0 := \sigma_*(\lvert \mathcal{I} u_0 \rvert^2\,\mathrm{d}\nu)$ on $S^k$ (with $\pi_0(S^k \setminus \sigma(D)) = 0$, in particular $\pi_0(\{N\}) = 0$). Since $\nu$ is non-atomic, $\pi_0(\{q\}) = 0$ for every $q \in S^k$. For each $p \in \mathbb{B}^{k+1} := \{p \in \mathbb{R}^{k+1} : \lvert p \rvert < 1\}$, define the conformal automorphism $\gamma_p : S^k \to S^k$ by
$$
\gamma_p(\xi) := \frac{(1 - \lvert p \rvert^2)\xi + 2(1 + p \cdot \xi)\,p}{1 + 2 p \cdot \xi + \lvert p \rvert^2} \qquad (\xi \in S^k).
\tag{4.8}
$$
Note that $1 + 2 p \cdot \xi + \lvert p \rvert^2 = \lvert \xi + p \rvert^2 \ge (1 - \lvert p \rvert)^2 > 0$, $\lvert \gamma_p(\xi) \rvert = 1$, $\gamma_{-p} \circ \gamma_p = \mathrm{id}_{S^k}$, and $\gamma_p^* g_{S^k} = J_p^2 g_{S^k}$ with $J_p(\xi) = (1 - \lvert p \rvert^2)/\lvert \xi + p \rvert^2 > 0$ (verified algebraically for all $k$ in `verify.py`, checks `T3_Mobius_*`). Define $\mathcal{F} : \overline{\mathbb{B}^{k+1}} \to \overline{\mathbb{B}^{k+1}}$ by $\mathcal{F}(p) := \int_{S^k} \gamma_p(\xi)\,\mathrm{d}\pi_0(\xi)$ for $\lvert p \rvert < 1$ and $\mathcal{F}(q) := q$ for $q \in S^k$. As $p \to q \in S^k$, $\gamma_p(\xi) \to \frac{2(1 + q \cdot \xi)q}{2(1 + q \cdot \xi)} = q$ for every $\xi \in S^k \setminus \{-q\}$, while $\pi_0(\{-q\}) = 0$ and $\lvert \gamma_p(\xi) \rvert = 1$; hence $\mathcal{F}$ is continuous on $\overline{\mathbb{B}^{k+1}}$ by dominated convergence. Since $\mathcal{F}\rvert_{S^k} = \mathrm{id}_{S^k}$, there must exist $p_* \in \mathbb{B}^{k+1}$ with $\mathcal{F}(p_*) = 0$ (otherwise $p \mapsto -\mathcal{F}(p)/\lvert \mathcal{F}(p) \rvert$ would be a continuous self-map of $\overline{\mathbb{B}^{k+1}}$ sending $q \mapsto -q$ on $S^k$ and having no fixed point, contradicting Brouwer's fixed-point theorem). Thus
$$
\int_D \bigl(\gamma_{p_*}(\sigma(x))\bigr)_a\,\lvert \mathcal{I} u_0(x) \rvert^2\,\mathrm{d}\nu(x) = \int_{S^k} \bigl(\gamma_{p_*}(\xi)\bigr)_a\,\mathrm{d}\pi_0(\xi) = 0 \qquad (a = 1, \dots, k + 1).
\tag{4.9}
$$

*Step 3: Coordinate test functions.* For $a = 1, \dots, k+1$, put $f_a(x) := (\gamma_{p_*}(\sigma(x)))_a$ and define $u_a \in \dot H_0^1(D)$ to correspond under $(4.7)$ to $\phi_a := (\gamma_{p_*})_a \phi_0$. Because $(\gamma_{p_*})_a \in C^\infty(S^k)$ is smooth and bounded with bounded gradient, multiplication by $(\gamma_{p_*})_a$ is bounded on $H^1(S^k)$ and preserves $C_c^\infty(\sigma(D))$, hence maps $H_0^1(\sigma(D))$ into itself; thus approximating $u_0$ by $w_j \in C_c^\infty(D)$ gives $f_a w_j \to u_a$ in $\dot H_0^1(D)$ and, by continuity of $\mathcal{I}$ and $\lvert f_a \rvert \le 1$, $\mathcal{I} u_a = f_a \mathcal{I} u_0$ in $L^2(D, \nu)$. By $(4.9)$ and $B u_0 = \lambda_0(B) u_0$,
$$
\langle u_a, u_0 \rangle_{\dot H^1} = \lambda_0(B)^{-1} \langle \mathcal{I} u_a, \mathcal{I} u_0 \rangle_{L^2(\nu)} = \lambda_0(B)^{-1} \int_D f_a \lvert \mathcal{I} u_0 \rvert^2\,\mathrm{d}\nu = 0,
$$
so each $u_a \in (\operatorname{span}\{u_0\})^\perp$. Therefore $\lVert \mathcal{I} u_a \rVert_{L^2(\nu)}^2 = \langle u_a, B u_a \rangle_{\dot H^1} \le \lambda_1(B)\lVert u_a \rVert_{\dot H^1}^2$, i.e., $\mu_1(\nu)\lVert \mathcal{I} u_a \rVert_{L^2(\nu)}^2 \le \lVert u_a \rVert_{\dot H^1}^2 = Q_{S^k}((\gamma_{p_*})_a \phi_0)$.

Now push $\phi_0$ forward conformally by $\gamma_{p_*}$: set $\hat\phi_0(\eta) := J_{p_*}(\gamma_{p_*}^{-1}(\eta))^{-(k-2)/2} \phi_0(\gamma_{p_*}^{-1}(\eta)) \in H^1(S^k)$. By $(4.6)$ applied to $\gamma_{p_*}^* g_{S^k} = J_{p_*}^2 g_{S^k}$ (approximating $\phi_0$ in $H^1(S^k)$ by $C_c^\infty(S^k)$), $Q_{S^k}$ is conformally invariant: $Q_{S^k}(\hat\phi_0) = Q_{S^k}(\phi_0) = \mu_0(\nu)$ and $Q_{S^k}((\gamma_{p_*})_a \phi_0) = Q_{S^k}(\eta_a \hat\phi_0)$. Using $\sum_{a=1}^{k+1} \eta_a^2 = 1$ and $\sum_{a=1}^{k+1} \lvert \nabla_{S^k} \eta_a \rvert_{S^k}^2 = k$ identically on $S^k$, we compute
$$
\sum_{a=1}^{k+1} \lvert \nabla_{S^k}(\eta_a \hat\phi_0) \rvert_{S^k}^2 = \hat\phi_0^2 \sum_{a=1}^{k+1} \lvert \nabla_{S^k}\eta_a \rvert_{S^k}^2 + \tfrac{1}{2}\bigl\langle \nabla_{S^k}(\hat\phi_0^2),\, \nabla_{S^k}\bigl(\textstyle\sum_a \eta_a^2\bigr)\bigr\rangle_{S^k} + \Bigl(\sum_{a=1}^{k+1}\eta_a^2\Bigr)\lvert \nabla_{S^k}\hat\phi_0 \rvert_{S^k}^2 = \lvert \nabla_{S^k}\hat\phi_0 \rvert_{S^k}^2 + k\,\hat\phi_0^2.
$$
Summing over $a = 1, \dots, k+1$ and dropping $\int_{S^k} \lvert \nabla_{S^k}\hat\phi_0 \rvert_{S^k}^2 \ge 0$ to bound $\int_{S^k} \hat\phi_0^2 \le \frac{4}{k(k-2)} Q_{S^k}(\hat\phi_0)$ yields
$$
\mu_1(\nu) = \mu_1(\nu) \sum_{a=1}^{k+1} \lVert \mathcal{I} u_a \rVert_{L^2(\nu)}^2 \le \sum_{a=1}^{k+1} Q_{S^k}(\eta_a \hat\phi_0) = Q_{S^k}(\hat\phi_0) + k \int_{S^k} \hat\phi_0^2\,\mathrm{dvol}_{S^k} \le \Bigl(1 + \frac{4}{k - 2}\Bigr) Q_{S^k}(\hat\phi_0) = \frac{k + 2}{k - 2}\,\mu_0(\nu),
$$
since $\sum_a \lVert \mathcal{I} u_a \rVert_{L^2(\nu)}^2 = \int_D (\sum_a f_a^2)\lvert \mathcal{I} u_0 \rvert^2\,\mathrm{d}\nu = 1$. Taking square roots gives $(4.4)$.

*Claims (1)--(3).* For (1), if $u \in H^1_{\mathrm{loc}}(\mathbb{R}^k)$ satisfies $\nabla u \in L^2(\mathbb{R}^k)$, then by the Deny--Lions theorem for $k \ge 3$ there exists a unique constant $c \in \mathbb{R}$ such that $\tilde u := u - c \in \dot H_0^1(\mathbb{R}^k)$. Since $m_0 > 0$, $\tilde u \in L^2(\mathbb{R}^k, \nu)$ (identifying $u$ with its quasi-continuous representative); if also $u \in L^2(\mathbb{R}^k, \nu)$, then $c = u - \tilde u \in L^2(\mathbb{R}^k, \nu)$. Because $\nu(\mathbb{R}^k) = \infty$, this forces $c = 0$, so $u \in \dot H_0^1(\mathbb{R}^k)$ (and $\dot H_0^1(\mathbb{R}^k \setminus Z) = \dot H_0^1(\mathbb{R}^k)$ whenever $\operatorname{Cap}_2(Z) = 0$). For (2), Fubini gives $\mu_0(\Delta_f) = \mu_0(\nu)$ and restriction to $Y$-independent functions gives $\mu_1(\Delta_f) \le \mu_1(\nu)$. For (3), taking $W_*(x) = \Omega(x)^2 = 4(1 + \lvert x \rvert^2)^{-2}$, we have $W_*(x)\,\mathrm{d}x = \Omega(x)^2 \Omega(x)^{-k}\,\mathrm{dvol}_{S^k} = \Omega(x)^{-(k-2)}\,\mathrm{dvol}_{S^k}$, so $(4.7)$ turns $-\Delta_{\mathbb{R}^k} u = m^2 W_* u$ into the round-sphere Yamabe equation $(-\Delta_{S^k} + \frac{1}{4} k(k-2))\phi = m^2 \phi$, whose eigenvalues are $\ell(\ell + k - 1) + \frac{1}{4} k(k-2)$ ($\ell = 0, 1, 2, \dots$), giving $\mu_0 = \frac{1}{4} k(k-2)$ ($\psi_0 = (1 + r^2)^{-(k-2)/2}$) and $\mu_1 = \frac{1}{4} k(k+2)$ ($\psi_1 = x_1(1 + r^2)^{-k/2}$, multiplicity $k+1$). Since $\int_0^\infty (1+r^2)^{-2} r^{k-1}\,\mathrm{d}r$ diverges for $k \ge 4$ (and equals $\pi/4$ for $k = 3$), $\nu(\mathbb{R}^k) = \infty$ for $k \ge 4$, and $-\Delta_{\mathbb{R}^k} W_*(r) = 16((k-6)r^2 + k)(1+r^2)^{-4}$, which equals $96(1+r^2)^{-4} > 0$ at $k = 6$ (all verified in `verify.py`, checks `T3_sat_*`). $\square$

*(Remark: when $\nu(\mathbb{R}^k) < \infty$, such as $W = (1+r^2)^{-10}$ or $W = \mathbf{1}_{B_1}$, the maximal/Cheeger domain contains the constant function $1$ and yields $m_0 = 0$; Theorem 3 instead bounds the Dirichlet-at-infinity problem on $\dot H_0^1(\mathbb{R}^k)$ when $\nu(\mathbb{R}^k) < \infty$, and the full unrestricted maximal domain when $\nu(\mathbb{R}^k) = \infty$.)*

---

## 5. Theorem 4: Perturbative Closed-String Worldsheet CFT Dichotomy and the Cigar / DS-LST Spectrum

Moving past two-derivative supergravity, we analyze exact perturbative closed-string backgrounds of critical Type IIA/IIB superstring theory with factorized worldsheet CFT $\mathbb{R}^{1,3} \times \mathcal{C}_{\mathrm{int}}$, where $\mathbb{R}^{1,3}$ carries four free bosons and fermions ($c_4 = \bar c_4 = 6$, using $c = 3/2$ per free chiral superfield) and $\mathcal{C}_{\mathrm{int}}$ is a unitary $\mathcal{N} = 1$ (or extended $\mathcal{N} = 2$) internal SCFT of central charge $c_{\mathrm{int}} = \bar c_{\mathrm{int}} = 9$ (so $c_{\mathrm{tot}} = 15$, light-cone transverse central charge $c_{\mathrm{lc}} = 3 + 9 = 12$). In the four-dimensional light-cone gauge, the physical Hilbert space is the GSO-projected subspace of $\mathcal{H}_{\mathbb{R}^2}^{\mathrm{lc}} \otimes \mathcal{H}_{\mathrm{int}}$, where $\mathbb{R}^2$ represents the two transverse spatial coordinates $(X^1, X^2)$ and their worldsheet fermions $(\psi^1, \psi^2)$, carrying the transverse helicity generator $\lambda = J_{12} = \lambda_L + \lambda_R$, while $\mathcal{C}_{\mathrm{int}}$ transforms trivially under $\mathrm{SO}(1,3)$ ($\lambda_{\mathrm{int}} = 0$). Let $h_0, \bar h_0 \ge 0$ denote the infima of the left- and right-moving conformal weights $L_0^{\mathrm{int}}$ and $\bar L_0^{\mathrm{int}}$ over the physical NS and $\overline{\mathrm{NS}}$ sectors of $\mathcal{C}_{\mathrm{int}}$ (including any delta-function-normalizable continuous states, and normalized so that an $\mathrm{SL}(2,\mathbb{C})$ vacuum has weight $0$, while Ramond states of a unitary $\mathcal{N}=1$ SCFT obey $L_0^{\mathrm{int}} \ge c_{\mathrm{int}}/24 = 3/8$).

**Theorem 4 (Worldsheet CFT dichotomy and exact DS-LST spin-2 spectrum).**
- **(a) Compact unitary $\mathcal{C}_{\mathrm{int}}$ (normalizable vacuum $\implies m_g = 0$).** *If $\mathcal{C}_{\mathrm{int}}$ contains a normalizable GSO-even NS--NS $\mathrm{SL}(2,\mathbb{C})$-invariant vacuum $\lvert 0 \rangle_{\mathrm{int}}$ with $h_{\mathrm{int}} = \bar h_{\mathrm{int}} = 0$, then the symmetric traceless state $\xi_{ij} \psi^i_{-1/2} \bar\psi^j_{-1/2} \lvert p \rangle \otimes \lvert 0 \rangle_{\mathrm{int}}$ ($i, j \in \{1, 2\}$, $p^2 = 0$; equivalently $e^{-\phi-\bar\phi} \xi_{\mu\nu} \psi^\mu \bar\psi^\nu e^{i p \cdot x} \lvert 0 \rangle_{\mathrm{int}}$ in the $(-1,-1)$ picture) survives both Type IIA and Type IIB GSO projections and yields a normalizable massless four-dimensional graviton ($m_g = 0$).*
- **(b) Gapped noncompact unitary $\mathcal{C}_{\mathrm{int}}$ (universal spin-2 mass lower bound).** *If $h_0 > 0$ or $\bar h_0 > 0$, then every physical four-dimensional spin-2 state (massless helicity $\lvert \lambda \rvert = 2$ or massive spin $j \ge 2$) across all four sectors (NS--NS, R--R, NS--R, R--NS) satisfies*
  $$
  M^2 \ge \frac{4}{\alpha'}\,\min\bigl\{\max(h_0, \bar h_0),\; 1\bigr\}.
  \tag{5.1}
  $$
  *In particular, if $0 < h_0 = \bar h_0 \le 1$ and the GSO-invariant NS--NS sector of $\mathcal{C}_{\mathrm{int}}$ contains states with $h_{\mathrm{int}} = \bar h_{\mathrm{int}}$ accumulating at $h_0$, then the exact spin-2 lower edge is $m_g^2 = 4 h_0 / \alpha' > 0$.*
- **(c) Explicit supersymmetric cigar / DS-LST background: positive continuum edge, zero isolated bound states below it, and $M_{\mathrm{Pl},4} = \infty$.** *For every integer $k \ge 2$, consider the critical Type IIA/IIB background*
  $$
  \mathbb{R}^{1,3} \times T^2 \times \frac{\mathrm{SL}(2,\mathbb{R})_k/\mathrm{U}(1) \times \mathrm{SU}(2)_k/\mathrm{U}(1)}{\mathbb{Z}_k}
  \tag{5.2}
  $$
  *(double-scaled little string theory compactified on $T^2$; `[GK99]` Sec. 3, `[IKPT04]` Secs. 3--4). It has $c_{\mathrm{cigar}} = 3 + \frac{6}{k}$, $c_{\mathrm{MM}} = 3 - \frac{6}{k}$, $c_{\mathrm{tot}} = 15$, smooth geometry with weak string coupling $g_s(\rho) = g_0/\cosh\rho \le g_0$ everywhere (arbitrarily small for $g_0 \ll 1$, with $g_s \to 0$ as $\rho \to \infty$), and $\mathcal{N} = 2$ 4D spacetime supersymmetry. In the exact $\mathcal{N} = 2$ discrete-plus-continuous torus partition function of `[IKPT04]` (Eqs. (4.28)--(4.29), setting aside the regularization-dependent residual term of `[IKPT04]` Sec. 3.3 Eq. (3.37), where splitting $\sum_{r \in \mathbb{Z}} = \sum_{r \ge 0} + \sum_{m \ge 1}$ gives $S_r(\tau) - 1$ for $r \ge 0$ and $S_{-m}(\tau) = q^m S_m(\tau)$ for $m \ge 1$ via `[IKPT04]` Eqs. (3.2) and (3.20), both starting at $q^1$ or higher, so every NS term has $h_{\mathrm{cigar}} \ge 1 + \frac{1}{4k} > \frac{1}{4k}$):*
  1. *The GSO-surviving NS--NS continuous representations ($j_{\mathrm{MM}} = 0$, $m = \bar m = 0$, radial momentum $s \in [0, \infty)$) produce a spin-2 continuum with masses $M^2(s) = \frac{1 + 4 s^2}{k\alpha'}$, attaining the exact lower edge*
     $$
     m_g^2 = \frac{1}{k\alpha'} > 0.
     \tag{5.3}
     $$
  2. *Every state in every unextended or spectrally flowed extended NS discrete-representation character $\mathrm{Ch}_d(j', r)$ (`[IKPT04]` Eqs. (3.14), (3.39), (4.29)) across the full unitarity interval $\frac{1}{2} \le j' \le \frac{k+1}{2}$ (corresponding to $-\frac{1}{2} \le j_{\mathrm{GK}} = j' - 1 \le \frac{k-1}{2}$ in `[GK99]`) and all $r \in \mathbb{Z}$ satisfies*
     $$
     h_{\mathrm{cigar}} \ge \frac{1}{2k} > \frac{1}{4k},
     \tag{5.4}
     $$
     *so **no** isolated discrete massive spin-2 state lies below the continuum threshold $m_g = (k\alpha')^{-1/2}$. (In particular, the discrete spin-2 states coupled to the bulk graviton in `[GK99]` Eq. (3.33), $M_{n,\ell}^2 = \frac{2}{\alpha'}(\ell + \frac{2}{k}(n-1)(k\ell - n))$ for $\ell = 2, 4, 6, \dots$ and $k\ell + 1 > 2n > k(\ell-1) + 1$, all satisfy $M_{n,\ell}^2 \ge 4/\alpha' > 1/(k\alpha')$.)*
  3. *This matches the 10D cigar supergravity spin-2 operator: with string-frame metric $\mathrm{d}s_{\mathrm{cigar}}^2 = k\alpha'(\mathrm{d}\rho^2 + \tanh^2\rho\,\mathrm{d}\theta^2)$ and $\Phi(\rho) = \Phi_0 - \log\cosh\rho$, one has $\mu(\rho) \propto \sinh(2\rho)$, Darboux potential $V_D(t) = \frac{1}{k\alpha'}(1 + 3\operatorname{csch}^2(2t/\sqrt{k\alpha'}))$ ($t = \sqrt{k\alpha'}\,\rho$), spectrum $[1/(k\alpha'), \infty)$ with no discrete bound states, linear-warp rate $\lambda_* = \frac{1}{4\sqrt{k\alpha'}}$ (Theorem 1(b) gives $m_g \le 2/\sqrt{k\alpha'}$, within a factor of $2$), and $M_{\mathrm{Pl},4}^2 \propto \int_0^\infty \sinh(2\rho)\,\mathrm{d}\rho = +\infty$. Thus $(5.2)$ has a positive spin-2 continuum edge on exact $\mathbb{R}^{1,3}$, but is asymptotically linear dilaton (not asymptotically 10D Minkowski) and holographically dual to a decoupled non-gravitational theory (`[GK99]` Sec. 3).*

*Proof.*
**(a)** In light-cone gauge, the NS--NS mass-shell condition is
$$
\frac{\alpha'}{4} M^2 = h_{4,\mathrm{lc}} + h_{\mathrm{int}} - \tfrac{1}{2} = \bar h_{4,\mathrm{lc}} + \bar h_{\mathrm{int}} - \tfrac{1}{2},
\tag{5.5}
$$
since the light-cone zero-point energy is $-c_{\mathrm{lc}}/24 = -12/24 = -1/2$. The operators $\psi^{\pm}_{-1/2} := \frac{1}{\sqrt{2}}(\psi^1_{-1/2} \pm i \psi^2_{-1/2})$ each carry weight $1/2$, odd left-moving worldsheet fermion number $(-1)^{F_L} = -1$, and helicity $\lambda_L = \pm 1$; similarly $\bar\psi^{\pm}_{-1/2}$ carry weight $1/2$, $(-1)^{F_R} = -1$, and $\lambda_R = \pm 1$. Because $\lvert 0 \rangle_{\mathrm{int}}$ has $h_{\mathrm{int}} = \bar h_{\mathrm{int}} = 0$ and is GSO-even (surviving together with $\psi^\pm_{-1/2}$ under the standard Type II GSO projection $(-1)^{F_L} = (-1)^{F_R} = +1$ in NS--NS, which assigns $-1$ to the NS tachyon ground state), the states $\psi^+_{-1/2}\bar\psi^+_{-1/2}\lvert 0 \rangle_{\mathrm{int}}$ and $\psi^-_{-1/2}\bar\psi^-_{-1/2}\lvert 0 \rangle_{\mathrm{int}}$ are normalizable, physical, carry helicity $\lambda = \pm 2$, and obey $M^2 = 0$.

**(b)** Any physical 4D spin-2 representation must contain a state of helicity $\lvert \lambda \rvert = 2$ (for $M = 0$, $\mathrm{SO}(2)$ is the little group and a massless spin-2 particle has $\lambda = \pm 2$; for $M > 0$, choosing the rest frame $p = (M, 0, 0, 0)$, $J_{12}$ is the Cartan generator of the $\mathrm{SO}(3)$ little group and every spin-$j$ representation with $j \ge 2$ contains a state of $J_{12} = +2$). Since $\lambda_{\mathrm{int}} = 0$, we need $\lvert \lambda_L + \lambda_R \rvert = 2$.
- *NS--R and R--NS:* One side has integer helicity and the other has half-integer helicity, so $\lambda \in \mathbb{Z} + \frac{1}{2}$ (spacetime fermions); no spin-2 states occur.
- *NS--NS:* The light-cone creation modes are $\alpha^{\pm}_{-m}$ ($m \in \mathbb{Z}_{\ge 1}$, weight $m$, helicity $\pm 1$) and $\psi^{\pm}_{-r}$ ($r \in \mathbb{Z}_{\ge 0} + \frac{1}{2}$, weight $r$, helicity $\pm 1$). Clearly $\lvert \lambda_L \rvert \ge 1 \implies h_{4,\mathrm{lc}} \ge 1/2$, and $\lvert \lambda_L \rvert \ge 2 \implies h_{4,\mathrm{lc}} \ge 3/2$ (since $(\psi^+_{-1/2})^2 = 0$ by Fermi statistics, the lowest-weight state of $\lambda_L = +2$ is $\alpha^+_{-1}\psi^+_{-1/2}\lvert 0 \rangle_{\mathrm{NS}}$ with weight $3/2$). The same holds for right-movers. To achieve $\lvert \lambda_L + \lambda_R \rvert = 2$, either $\lvert \lambda_L \rvert \ge 2$ (giving $\frac{\alpha'}{4} M^2 \ge 1 + h_0$), or $\lvert \lambda_R \rvert \ge 2$ (giving $\frac{\alpha'}{4} M^2 \ge 1 + \bar h_0$), or $\lvert \lambda_L \rvert = \lvert \lambda_R \rvert = 1$ (giving $h_{4,\mathrm{lc}} \ge 1/2$, $\bar h_{4,\mathrm{lc}} \ge 1/2$, hence $\frac{\alpha'}{4} M^2 \ge \max(h_0, \bar h_0)$ by $(5.5)$). Thus $\frac{\alpha'}{4} M^2 \ge \max(h_0, \bar h_0)$ in all NS--NS spin-2 states.
- *R--R:* In the Ramond sector, the $\mathbb{R}^2$ Ramond ground states $\lvert \pm \frac{1}{2} \rangle_{\mathrm{R}}$ have weight $2 \cdot \frac{1}{16} = \frac{1}{8}$ and helicity $\lambda_L = \pm \frac{1}{2}$, and by unitarity $h_{\mathrm{int}} \ge c_{\mathrm{int}}/24 = \frac{3}{8}$. Thus $(5.5)$ reads $\frac{\alpha'}{4} M^2 = (h_{4,\mathrm{lc}} - \frac{1}{8}) + (h_{\mathrm{int}} - \frac{3}{8})$, with both terms nonnegative (and identically for right-movers). Since the ground states satisfy $\lvert \lambda_L + \lambda_R \rvert \le 1$, reaching $\lvert \lambda_L + \lambda_R \rvert = 2$ requires exciting at least one oscillator $\alpha^{\pm}_{-m}$ or $\psi^{\pm}_{-m}$ ($m \in \mathbb{Z}_{\ge 1}$) on at least one side, raising $h_{4,\mathrm{lc}} - \frac{1}{8} \ge 1$ or $\bar h_{4,\mathrm{lc}} - \frac{1}{8} \ge 1$. Level matching gives $\frac{\alpha'}{4} M^2 \ge 1$.

Combining both bosonic sectors gives $(5.1)$. If $0 < h_0 = \bar h_0 \le 1$ and GSO-even NS--NS internal states accumulate at $h_0$, tensoring with $\psi^+_{-1/2}\bar\psi^+_{-1/2}$ achieves $M^2 \downarrow 4 h_0 / \alpha'$.

**(c)** Using $c_4 = 6$, $c_{T^2} = 3$, $c_{\mathrm{cigar}} = 3 + \frac{6}{k}$, and $c_{\mathrm{MM}} = 3 - \frac{6}{k}$ gives $c_{\mathrm{tot}} = 15$, and note $\frac{c_{\mathrm{cigar}}}{24} = \frac{1}{8} + \frac{1}{4k}$, so the factor $\eta(\tau)^{-3} \sim q^{-1/8}$ in the $\mathcal{N} = 2$ characters of `[IKPT04]` leaves a residual offset $+\frac{1}{4k}$ between the explicit $q$-exponent $\Delta$ (representing $h - c_{\mathrm{cigar}}/24 + 1/8$) and the conformal weight $h = \Delta + \frac{1}{4k}$.

For (1), in the continuous NS ($a = 0$) character $\mathrm{Ch}_c(s, m)\bigl[{0 \atop b}\bigr](\tau, 0) = q^{s^2/k}\,\frac{\vartheta[{0 \atop b}](\tau, 0)}{\eta(\tau)^3}\,\Theta_{2m, k}(\tau, 0)$ (obtained by summing the unextended character `[IKPT04]` Eq. (3.30), which carries $\eta(\tau)^{-3}$, over $m + kn$; note that `[IKPT04]` Eq. (3.32) has a minor typesetting typo printing $\eta(\tau)$ in place of $\eta(\tau)^3$, while Eqs. (3.30) and (3.33) give the exact denominator), every term has $\Delta \ge \frac{s^2}{k} + k(n + \frac{m}{k})^2 \ge 0$, so $h_{\mathrm{cigar}} = \frac{1}{4k} + \frac{s^2 + (m + kn)^2}{k} \ge \frac{1}{4k}$, with equality at $s = 0$, $m = 0$, $n = 0$. In the Type IIA/IIB partition function $Z_{\mathrm{DLST}}^C$ (`[IKPT04]` Eq. (4.28), replacing $\mathbb{R}^{1,5}$'s two extra dimensions by $T^2$, whose NS vacuum has $h_{T^2} = 0$ and $(-1)^F = +1$), the sector $j_{\mathrm{MM}} = 0$, $m = \bar m = 0$ multiplies $\mathrm{Ch}_c(s, 0)\bigl[{0 \atop b}\bigr]\,C_0^0\bigl[{0 \atop b}\bigr]\,\vartheta\bigl[{0 \atop b}\bigr]^2/\eta^2$ (times its right-moving conjugate), whose leading $q^{s^2/k}$ factor expands as $(1 + 2(-1)^b q^{1/2} + \cdots)(1 + O(q^{1/2}))(1 + 4(-1)^b q^{1/2} + \cdots)$. Summing $\frac{1}{2}\sum_{b \in \{0,1\}} (-1)^b$ (and $\frac{1}{2}\sum_{\bar b \in \{0,1\}} (-1)^{\bar b}$; note the Type IIA/IIB factor $(-1)^{\eta \bar a \bar b} = +1$ for $\bar a = 0$) cancels the $q^0$ tachyon and retains the $q^{1/2}\bar q^{1/2}$ term containing $\psi^\pm_{-1/2}\bar\psi^\pm_{-1/2}$ with coefficient $+1$ for all $s \in [0, \infty)$, yielding $M^2(s) = \frac{4}{\alpha'}(\frac{1}{4k} + \frac{s^2}{k}) = \frac{1 + 4s^2}{k\alpha'}$ (matching `[GK99]` Eq. (3.22) in units $\alpha' = 2$, where $M^2 = \frac{1 + 4s^2}{2k}$).

For (2), every NS ($a = 0$) extended discrete character $\mathrm{Ch}_d(j', r)\bigl[{0 \atop b}\bigr](\tau, \nu)$ (`[IKPT04]` Eqs. (3.39) and (4.29), summing the unextended character Eq. (3.14), where Eq. (3.14) places the leading minus sign in front of the entire fraction rather than solely before $(j' - 1/2)^2$ as correctly printed in Eqs. (3.39)--(3.40), with $j' \in [\frac{1}{2}, \frac{k+1}{2}]$ and $r \in \mathbb{Z}$) is a sum over $n \in \mathbb{Z}$ of terms indexed by the integer $r' := r + kn \in \mathbb{Z}$:
$$
\frac{1}{\eta(\tau)^3}\,q^{\bigl(-(j' - 1/2)^2 + (j' + r')^2\bigr)/k}\,z^{2(j'+r')/k}\,\frac{\vartheta\bigl[{0 \atop b}\bigr](\tau, \nu)}{1 + (-1)^b z\,q^{1/2 + r'}}.
\tag{5.6}
$$
Recall the Jacobi triple product $\vartheta\bigl[{0 \atop b}\bigr](\tau, \nu) = \prod_{\ell=1}^\infty (1 - q^\ell)(1 + (-1)^b z q^{\ell - 1/2})(1 + (-1)^b z^{-1} q^{\ell - 1/2})$.
- If $r' \ge 0$, the denominator $1 + (-1)^b z q^{1/2 + r'}$ cancels the factor $\ell = r' + 1$ in the first fermion product, leaving nonnegative powers of $q$, so every state in this summand has
  $$
  h_{\mathrm{cigar}} \ge \frac{-(j' - \tfrac{1}{2})^2 + (j' + r')^2 + \tfrac{1}{4}}{k} = \frac{j' + 2 j' r' + (r')^2}{k} = \frac{1}{2k} + \frac{(j' - \tfrac{1}{2})(1 + 2r') + (r')^2 + r'}{k} \ge \frac{1}{2k},
  $$
  since $j' \ge \frac{1}{2}$ and $r' \ge 0$.
- If $r' = -p$ with $p \in \mathbb{Z}_{\ge 1}$, rewrite $(1 + (-1)^b z q^{-(p - 1/2)})^{-1} = (-1)^b z^{-1} q^{p - 1/2}(1 + (-1)^b z^{-1} q^{p - 1/2})^{-1}$, which cancels the factor $\ell = p$ in the second fermion product and contributes a minimum shift $q^{p - 1/2}$. Writing $j' = \frac{k+1}{2} - \delta_j$ ($\delta_j \ge 0$) and $p = 1 + \delta_p$ ($\delta_p \ge 0$), every state in this summand has
  $$
  h_{\mathrm{cigar}} \ge \frac{-(j' - \tfrac{1}{2})^2 + (j' - p)^2 + \tfrac{1}{4}}{k} + p - \frac{1}{2} = \frac{1}{2k} + \frac{\delta_j(1 + 2\delta_p) + \delta_p^2 + \delta_p}{k} \ge \frac{1}{2k}.
  $$
Since the unitary minimal-model characters $C_m^{j_{\mathrm{MM}}}$ and $T^2$ sector have $h_{\mathrm{MM}} \ge 0$ and $h_{T^2} \ge 0$, every discrete NS state has $h_{\mathrm{int}} \ge \frac{1}{2k} > \frac{1}{4k}$ (and in the R sector $h_{\mathrm{cigar}} \ge c_{\mathrm{cigar}}/24$, giving $\frac{\alpha'}{4} M^2 \ge 1$ for spin 2 by part (b); verified symbolically and exhaustively for $k = 2, \dots, 12$ in `verify.py`, Section 4). Since $\frac{1}{4k} \le \frac{1}{8} < 1$ for all $k \ge 2$, part (b) combines with (1) and (2) to give $m_g^2 = \frac{1}{k\alpha'}$ with no discrete spin-2 states below $\frac{2}{k\alpha'}$ (hence none below the continuum edge $\frac{1}{k\alpha'}$).

For (3), in the 10D Einstein frame $\mathrm{d}s_{10,E}^2 = e^{-\Phi/2}\mathrm{d}s_{10,s}^2$ with $A_s = 0$, $e^{2A_E} = e^{-\Phi_0/2}\cosh^{1/2}\rho$, $g = k\alpha'(\mathrm{d}\rho^2 + \tanh^2\rho\,\mathrm{d}\theta^2) + g_{\mathrm{compact}}$, and $e^{8A_E} = e^{-2\Phi} = e^{-2\Phi_0}\cosh^2\rho$, so $\mu(\rho) \propto \cosh^2\rho \tanh\rho = \frac{1}{2}\sinh(2\rho)$. With $F(\rho) = \frac{1}{2}\log\sinh(2\rho)$, one finds $(F_\rho)^2 - F_{\rho\rho} = 1 + 3\operatorname{csch}^2(2\rho)$ and $U_{\rho\rho}/U = \frac{16(\sinh^4\rho + \sinh^2\rho + 1)}{9\sinh^2(2\rho)} > 0$. Setting $t = \sqrt{k\alpha'}\,\rho \in (0, \infty)$ gives $H_D^{\mathrm{Dir}} = -\mathrm{d}^2/\mathrm{d}t^2 + \frac{1}{k\alpha'}(1 + 3\operatorname{csch}^2(2t/\sqrt{k\alpha'}))$: since $V_D(t) \to \frac{1}{k\alpha'}$ as $t \to \infty$ and $V_D(t) > \frac{1}{k\alpha'}$ everywhere, $\sigma(L_0) = \sigma(H_D^{\mathrm{Dir}}) = [\frac{1}{k\alpha'}, \infty)$ with no discrete eigenvalues. Finally, $\mathrm{d}\hat r = e^{A_E}\sqrt{k\alpha'}\,\mathrm{d}\rho \sim 2^{-1/4} e^{-\Phi_0/4}\sqrt{k\alpha'}\,e^{\rho/4}\,\mathrm{d}\rho$ gives $\hat r \sim 4\sqrt{k\alpha'}\,e^{A_E}$, so $\lambda_* = \frac{1}{4\sqrt{k\alpha'}}$ (and $q_* = \frac{1}{\sqrt{k\alpha'}}$ in Theorem 1(c)), while $\int_0^\infty \sinh(2\rho)\,\mathrm{d}\rho = \infty$. $\square$

---

## 6. Unified Comparison and Status of PC-12989

The table below synthesizes all regimes for $\mathbb{R}^{1,3} \times_w X_6$ (and $D = d+n$):

| Background class | Warped vol. $M_{\mathrm{Pl},4}^2$ | Optical completeness | Spin-2 lower edge $m_g$ | Hierarchy $m_1/m_0$ | Bulk UV asymptotics | Governing result |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Compact / finite $m(X_n)$ | Finite | Complete (or finite-vol. end) | $m_0 = 0$ (massless) | Radial: $m_k \le k m_1$ (Thm. 2(c)) | Compact / finite $m$ | `[DDMT23]` Sec. 3.3 |
| Exterior REC, $\hat g$-complete, $e^A = o(\hat r)$ (incl. compact O-planes, DGP `[DGP00]`, `[AMV02]`, `[GRS00]`, $\mathrm{D}p+1$, UV $\mathrm{D}6$) | Infinite | Automatic (Thm. 1(b)) | $m_g = 0$ ($0 \in \sigma_{\mathrm{ess}}(T)$) | Continuum to $0$ | Asympt. flat / conical / sublinear | **Theorem 1(a)--(b)** |
| 10D string frame, $A_s \le A_{s,\max}$, $\hat g_s$-complete, $g_s$ subexp. decay | Infinite | Automatic (Thm. 1(c)) | $m_g = 0$ | Continuum to $0$ | Bounded or subexp. $1/g_s$ | **Theorem 1(c)** |
| Near-horizon $\mathrm{D}5$/$\mathrm{NS}5$, cigar / DS-LST $(5.2)$ | Infinite | Complete ($\lambda_* = \frac{1}{4\sqrt{k\alpha'}}$) | $m_g = (k\alpha')^{-1/2} > 0$ | $1$ (continuum; no discrete $< m_g$) | Asympt. linear dilaton (decoupled) | **Thms. 1, 2, 4(c)** |
| Confining cohom.-1 UV AdS (e.g. $\mathrm{AdS}_7$ soliton $\times S^4$ `[Wit98]`) | Infinite | Incomplete ($t_{\mathrm{tip}} < \infty$) | $m_0 \in (4.2291, 4.7648)$ | $m_k \le (k+1) m_0$ ($m_1 \le 2 m_0$) | Asympt. $\mathrm{AdS}_7 \times S^4$ (decoupled) | **Theorem 2(b), (d)** |
| Non-symmetric conformal $\mathbb{R}^k$ ($k \ge 3$: $\mathrm{D}3$--$\mathrm{D}6$, $\mathrm{NS}5$, $\mathrm{M}5$, $\mathrm{D}4$--$\mathrm{NS}5$, DGP $\nu$) | Infinite ($k \ge 4$) | Typically incomplete | $m_0 = 0$ or $m_0 > 0$ | $m_1/m_0 \le \sqrt{\frac{k+2}{k-2}}$ (sharp) | E.g. asympt. $\mathrm{AdS}_5 \times S^5$ | **Theorem 3** |
| Factorized CFT $\mathbb{R}^{1,3} \times \mathcal{C}_{\mathrm{int}}$ (compact vs. gapped noncompact) | Finite vs. infinite | Exact in $\alpha'$ | $0$ vs. $\ge \frac{2}{\sqrt{\alpha'}}\sqrt{\min(\max(h_0,\bar h_0), 1)}$ | No bound state $< m_g$ in $(5.2)$ | Compact vs. linear dilaton | **Theorem 4** |
| Interior negative-tension brane $(3.17)$, Dirichlet wall, lin.-dil. + DGP $(3.20)$ | Infinite | Incomplete or complete | $m_0 > 0$ | $m_1/m_0 \to \infty$ | $\mathrm{AdS}_5$ or linear dilaton | **Thm. 2 counterexamples** |
| $\mathrm{AdS}_4$ Karch--Randall / `[BL18]` ($\Lambda_4 < 0$) | Infinite | Incomplete / strip | $m_0 > 0$ ($\ll \lvert \Lambda_4 \rvert^{1/2}$) | $m_1/m_0 \to \infty$ | $\mathrm{AdS}_5 \times S^5$ throats | `[BL18]`, Thm. 2 contrast |

Thus, within two-derivative supergravity with exterior REC and within factorized perturbative Type II worldsheet CFTs, no asymptotically 10D/11D Minkowski string vacuum achieves $m_g > 0$, and even when one allows asymptotically linear-dilaton or asymptotically AdS UV boundaries (with exact $\mathbb{R}^{1,3}$ slices and $M_{\mathrm{Pl},4} = \infty$), any cohomogeneity-1 or conformal-$\mathbb{R}^k$ ($k \ge 3$) solution (as well as the exact DS-LST cigar CFT) admits **no** isolated massive spin-2 mode separated from the rest of the tower or continuum. The remaining open directions listed in Section 0 (nonperturbative vacua, non-compactly supported higher-derivative corrections, generic non-symmetric non-conformally-flat optically incomplete $\mathbb{R}^{1,3} \times_w X_6$ or non-compact O-planes, and non-factorized worldsheet CFTs) explain why we classify this contribution as a **partial result** rather than a complete resolution of PC-12989.

---

## 7. References

Every source below was opened and verified directly against its primary text; INSPIRE-HEP records were checked for errata, addenda, and withdrawals (none found; `[WY16]` is a pure-mathematics preprint not indexed in INSPIRE-HEP).

- `[AMV02]` I. Antoniadis, R. Minasian, and P. Vanhove, *Non-compact Calabi--Yau manifolds and localized gravity*, Nucl. Phys. B 648 (2003) 69, https://arxiv.org/abs/hep-th/0209030 (v2, 18 Nov 2002), DOI: 10.1016/S0550-3213(02)00974-4.
- `[BE11]` C. Bachas and J. Estes, *Spin-2 spectrum of defect theories*, JHEP 06 (2011) 005, https://arxiv.org/abs/1103.2800 (v2), DOI: 10.1007/JHEP06(2011)005.
- `[BL18]` C. Bachas and I. Lavdas, *Massive Anti-de Sitter Gravity from String Theory*, JHEP 11 (2018) 003, https://arxiv.org/abs/1807.00591 (v2), DOI: 10.1007/JHEP11(2018)003.
- `[DDMT21]` G. B. De Luca, N. De Ponti, A. Mondino, and A. Tomasiello, *Cheeger bounds on spin-two fields*, JHEP 12 (2021) 217, https://arxiv.org/abs/2109.11560 (v1), DOI: 10.1007/JHEP12(2021)217.
- `[DDMT23]` G. B. De Luca, N. De Ponti, A. Mondino, and A. Tomasiello, *Harmonic functions and gravity localization*, JHEP 09 (2023) 127, https://arxiv.org/abs/2306.05456 (v1), DOI: 10.1007/JHEP09(2023)127.
- `[DDMT25]` G. B. De Luca, N. De Ponti, A. Mondino, and A. Tomasiello, *Cheng's eigenvalue comparison on metric measure spaces and applications*, https://arxiv.org/abs/2507.23671 (v2).
- `[DGP00]` G. R. Dvali, G. Gabadadze, and M. Porrati, *4D gravity on a brane in 5D Minkowski space*, Phys. Lett. B 485 (2000) 208, https://arxiv.org/abs/hep-th/0005016 (v2, 25 May 2000), DOI: 10.1016/S0370-2693(00)00669-9.
- `[DT21]` G. B. De Luca and A. Tomasiello, *Leaps and bounds towards scale separation*, JHEP 12 (2021) 086, https://arxiv.org/abs/2104.12773 (v2), DOI: 10.1007/JHEP12(2021)086.
- `[EJP22]` L. Engelbrecht, C. R. T. Jones, and S. Paranjape, *Supersymmetric Massive Gravity*, JHEP 10 (2022) 130, https://arxiv.org/abs/2205.12982 (v2, 3 Mar 2024), DOI: 10.1007/JHEP10(2022)130; SCOAP3 PDF: https://scoap3-prod-backend.s3.cern.ch/media/files/73408/10.1007/JHEP10%282022%29130_a.pdf
- `[GK99]` A. Giveon and D. Kutasov, *Little string theory in a double scaling limit*, JHEP 10 (1999) 034, https://arxiv.org/abs/hep-th/9909110 (v2), DOI: 10.1088/1126-6708/1999/10/034.
- `[GRS00]` R. Gregory, V. A. Rubakov, and S. M. Sibiryakov, *Opening up extra dimensions at ultra-large scales*, Phys. Rev. Lett. 84 (2000) 5928, https://arxiv.org/abs/hep-th/0002072 (v2, 18 Feb 2000), DOI: 10.1103/PhysRevLett.84.5928.
- `[IKPT04]` D. Israel, C. Kounnas, A. Pakman, and J. Troost, *The partition function of the supersymmetric two-dimensional black hole and little string theory*, JHEP 06 (2004) 033, https://arxiv.org/abs/hep-th/0403237 (v2, 5 Aug 2004), DOI: 10.1088/1126-6708/2004/06/033.
- `[KLP18]` D. Klaewer, D. Lust, and E. Palti, *A Spin-2 Conjecture on the Swampland*, Fortsch. Phys. 67 (2019) 1800102, https://arxiv.org/abs/1811.07908 (v2, 29 Nov 2018), DOI: 10.1002/prop.201800102.
- `[MN00]` J. M. Maldacena and C. Nunez, *Supergravity description of field theories on curved manifolds and a no go theorem*, Int. J. Mod. Phys. A 16 (2001) 822, https://arxiv.org/abs/hep-th/0007018 (v2), DOI: 10.1142/S0217751X01003937.
- `[Wit98]` E. Witten, *Anti-de Sitter space, thermal phase transition, and confinement in gauge theories*, Adv. Theor. Math. Phys. 2 (1998) 505, https://arxiv.org/abs/hep-th/9803131 (v2, 7 Apr 1998), DOI: 10.4310/ATMP.1998.v2.n3.a3.
- `[WY16]` W. Wylie and D. Yeroshkin, *On the geometry of Riemannian manifolds with density*, https://arxiv.org/abs/1602.08000 (v1, 25 Feb 2016).
