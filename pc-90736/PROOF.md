# Rigorous Bounds, Asymptotics, and Structural Reductions for the One-Dimensional Bose–Hubbard Model at Unit Filling (PC-90736)

## 1. Introduction, Model, Scope, and Main Results

### 1.1. Model and definitions

We study the one-dimensional Bose–Hubbard model with the full, untruncated bosonic occupation space at every site, on-site repulsion $U = 1$, and hopping amplitude $g = t/U > 0$. The canonical bosonic operators satisfy $[b_i, b_j^\dagger] = \delta_{ij}$ and $[b_i, b_j] = 0$, with number operators $n_j = b_j^\dagger b_j$ having spectrum $\mathbb{Z}_{\ge 0} = \{0, 1, 2, \dots\}$. For $L \ge 3$, on the ring $C_L = \mathbb{Z}/L\mathbb{Z}$ (identifying $b_0 \equiv b_L$ and $b_{L+1} \equiv b_1$),
$$H_L(g) = -g \sum_{j=1}^{L} \bigl(b_j^\dagger b_{j+1} + b_{j+1}^\dagger b_j\bigr) + \frac{1}{2} \sum_{j=1}^{L} n_j(n_j - 1). \tag{1}$$
For every integer $L \ge 1$, on the open chain $P_L = \{1, \dots, L\}$, we write
$$H_L^\circ(g) = -g \sum_{j=1}^{L-1} \bigl(b_j^\dagger b_{j+1} + b_{j+1}^\dagger b_j\bigr) + \frac{1}{2} \sum_{j=1}^{L} n_j(n_j - 1), \tag{2}$$
where the first sum is empty for $L = 1$; for $L \ge 3$ this is $H_L(g)$ with the bond $\{L, 1\}$ removed. We write $V_L := \frac{1}{2}\sum_{j=1}^L n_j(n_j - 1)$ and $\hat N := \sum_{j=1}^L n_j$ (writing $N$ when the eigenvalue or operator is clear from context). Both $H_L(g)$ and $H_L^\circ(g)$ conserve $\hat N$, and each $N$-particle sector $\mathcal{H}_{L,N}$ ($N \in \mathbb{Z}_{\ge 0}$) has finite dimension $\binom{L+N-1}{N}$.

Let $E_{L,N}(g)$ ($L \ge 3$) and $E_{L,N}^\circ(g)$ ($L \ge 1$) denote the lowest eigenvalues of $H_L(g)$ and $H_L^\circ(g)$ on $\mathcal{H}_{L,N}$. For rational $\rho = p/q \ge 0$ ($p \in \mathbb{Z}_{\ge 0}$, $q \in \mathbb{Z}_{\ge 1}$), the thermodynamic energy density is
$$e(\rho, g) = \lim_{k \to \infty} \frac{E_{kq, kp}^\circ(g)}{kq}, \tag{3}$$
which exists, is independent of the representation $p/q$, and is finite and convex on $\mathbb{Q}_{\ge 0}$ (proved in Proposition 2.1). Its one-sided derivatives $\partial_\rho^\pm e(1, g)$ along $\mathbb{Q}_{\ge 0}$ exist and are finite, defining the thermodynamic charge gap and critical coupling
$$\Delta_c(g) = \partial_\rho^+ e(1, g) - \partial_\rho^- e(1, g) \ge 0, \qquad g_c = \sup\{g > 0 : \Delta_c(g) > 0\} \in [0, \infty]. \tag{4}$$

On the ring $C_L$ ($L \ge 3$) at $N = L$, the ground state $\Psi_L(g) \in \mathcal{H}_{L,L}$ is unique (up to phase) and chosen normalized with strictly positive coefficients in the occupation basis. For $r \in \mathbb{Z}_{\ge 0}$ (with $b_r$ indexed modulo $L$), set $G_L(r) = G_L(r; g) := \langle \Psi_L(g), b_0^\dagger b_r \Psi_L(g) \rangle > 0$, and take $L \to \infty$ before $r \to \infty$:
$$G_g^-(r) = \liminf_{L \to \infty} G_L(r), \qquad G_g^+(r) = \limsup_{L \to \infty} G_L(r). \tag{5}$$
The exponent $\eta(g)$ exists if $G_g^-(r) > 0$ for all sufficiently large $r$ and
$$\eta(g) = \lim_{r \to \infty} \frac{-\ln G_g^-(r)}{\ln r} = \lim_{r \to \infty} \frac{-\ln G_g^+(r)}{\ln r}$$
with both limits finite and equal (in the convention $\eta = 1/(2K)$).

### 1.2. Scope and status

This document records a **partial result** on PC-90736 (issue #5731). **Parts 1, 2, and 3 of the Task, as well as Milestones 1, 2, 3, and 4, remain open**: we neither prove nor disprove $g_c < \infty$, the existence of algebraic order $G_g^-(r) \ge c_g r^{-\eta_g}$ as $r \to \infty$, or the critical exponent $\eta(g_c) = 1/4$.

Instead, we establish five strictly rigorous, logically self-contained theorems for the exact untruncated model (1)–(5), with no occupation cutoff, no bosonization, and no external theorems invoked beyond standard calculus, complex analysis, measure theory, and finite-dimensional linear algebra. Theorems 1–4 are unconditional; Theorem 5 is explicitly conditional on a uniform quadratic static density-response bound. **Computer-assistance disclosure:** Theorem 1(c) is the sole computer-assisted result in this document; it relies on an exact arbitrary-precision integer Collatz–Wielandt verification (with outward-rounded Taylor-series bounds for exponentials) executed by `verify.py`. All other results—including Theorems 1(a), 1(b), 1(d), 2, 3, 4, and 5—have completely analytic, hand-verifiable proofs.

### 1.3. Main results

**Theorem 1 (Strong-coupling Mott phase and asymptotics; unconditional).**
Set $g_{\mathrm{MF}} := \frac{3 - 2\sqrt{2}}{2} \approx 0.085786$ and, for $g \in (0, g_{\mathrm{MF}})$,
$$\mu_\pm^{\mathrm{MF}}(g) := \frac{1 - 2g \pm \sqrt{1 - 12g + 4g^2}}{2} \in (0, 1).$$

*(a) Full Gutzwiller mean-field lobe and RPA correlation bound.* For every $g \in (0, g_{\mathrm{MF}})$, every $L \ge 3$, and both $\Gamma = P_L$ ($E = E^\circ$) and $\Gamma = C_L$ ($E = E$),
$$E_{L, L+q}(g) - E_{L, L}(g) \ge \mu_+^{\mathrm{MF}}(g)\, q \quad (q \ge 1), \qquad E_{L, L-q}(g) - E_{L, L}(g) \ge -\mu_-^{\mathrm{MF}}(g)\, q \quad (1 \le q \le L). \tag{6}$$
Consequently, $\partial_\rho^+ e(1, g) \ge \mu_+^{\mathrm{MF}}(g)$, $\partial_\rho^- e(1, g) \le \mu_-^{\mathrm{MF}}(g)$, and $\Delta_c(g) \ge \sqrt{1 - 12g + 4g^2} > 0$. Moreover, for every $L \ge 3$ and $1 \le r \le L - 1$,
$$G_L(r) \le \frac{1}{L} \sum_{m=0}^{L-1} \frac{3 - 2g\cos q_m}{2\sqrt{1 - 12g\cos q_m + 4g^2\cos^2 q_m}} \cos(q_m r), \qquad q_m = \frac{2\pi m}{L}, \tag{7}$$
and hence for every $r \ge 1$,
$$G_g^+(r) \le \int_{-\pi}^{\pi} \frac{dq}{2\pi} \frac{3 - 2g\cos q}{2\sqrt{1 - 12g\cos q + 4g^2\cos^2 q}} \cos(qr) \le \frac{2}{\sqrt{1 - (g/g_{\mathrm{MF}})^2}}\, e^{-r \operatorname{arccosh}(g_{\mathrm{MF}}/g)}. \tag{8}$$

*(b) Purely analytic bound beyond mean field.* For $\mu \in (0, 1)$, with $a = 1 - \mu$ and $b = \mu$, set
$$S(\mu) := 4\left[\left(\frac{2}{a} + \frac{1}{b}\right)^3 + \frac{8}{a^3} + \frac{8}{a^2} + \frac{4}{b^2} + \frac{1}{b^3} + \frac{2}{a} + \frac{4}{b} + \frac{3(1+a)^2}{a^2(2+a)}\right]. \tag{9}$$
Then $S(2/5) = \frac{449165}{351}$. For every $g \in \bigl(0, (351/449165)^{1/3}\bigr)$, we have $\Delta_c(g) > 0$ and $G_g^+(r) \le C(g)\bigl(S(2/5)^{1/3} g\bigr)^r$ for all $r \ge 1$ (for a finite $C(g)$); in particular $g_c \ge (351/449165)^{1/3} > 0.0921$. Furthermore, $\Delta_c(g) \ge 0.03$ for all $g \in (0, 0.092]$.

*(c) Computer-assisted transfer-matrix bound.* (Verified via exact integer Collatz–Wielandt certificates in `verify.py`.) For every $g \in (0, 1000/9387)$ (in particular for all $g \le 0.1065$), we have $\Delta_c(g) \ge 0.02$ and there exists $C(g) < \infty$ such that $G_g^+(r) \le C(g)(9.387\, g)^r$ for all $r \ge 1$. Hence
$$g_c \ge \frac{1000}{9387} > 0.1065. \tag{10}$$
Moreover, for every $g \in (0, 100/986)$ (in particular for all $g \le 0.10$), $\Delta_c(g) \ge 0.17$.

*(d) Explicit strong-coupling asymptotics.* For all $g \in (0, 1/24]$,
$$-4g^2 - 3456 g^4 \le e(1, g) \le -4g^2 + 129 g^4. \tag{11}$$
For all $g \in (0, 1/50]$,
$$4g - 200 g^2 \le G_g^-(1) \le G_g^+(1) \le 4g + 6912 g^3, \qquad 1 - 6g - 20 g^2 \le \Delta_c(g) \le 1 - 6g + 662 g^2. \tag{12}$$

**Theorem 2 (Weak-coupling Bogoliubov law and mesoscopic coherence; unconditional).**

*(a) Two-term energy density.* For every compact interval $[\rho_{\min}, \rho_{\max}] \subset (0, \infty)$, there exist constants $g_0 \ge 2$ and $C < \infty$ depending only on $\rho_{\min}, \rho_{\max}$ such that for all $g \ge g_0$ and all $\rho \in [\rho_{\min}, \rho_{\max}] \cap \mathbb{Q}$,
$$-C g^{-3/5} \le e(\rho, g) - \left(-2g\rho + \frac{1}{2}\rho^2 - \frac{\sqrt{2}}{3\pi}\frac{\rho^{3/2}}{\sqrt{g}}\right) \le C \frac{(\ln g)^2}{g}. \tag{13}$$

*(b) Local observables and chemical potentials at unit filling.* There exist absolute constants $g_1 \ge 2$ and $C < \infty$ such that for all $g \ge g_1$,
$$\left|\bigl(1 - G_g^\pm(1)\bigr) - \frac{1}{6\pi\sqrt{2}}\, g^{-3/2}\right| \le C g^{-31/20}, \tag{14}$$
both $\liminf_{L\to\infty} \langle \Psi_L(g), n_0(n_0 - 1) \Psi_L(g) \rangle$ and $\limsup_{L\to\infty} \langle \Psi_L(g), n_0(n_0 - 1) \Psi_L(g) \rangle$ lie within $C g^{-11/20}$ of $1 - \frac{\sqrt{2}}{\pi} g^{-1/2}$, and
$$-2g + 1 - \frac{5}{3\pi\sqrt{2g}} - C g^{-11/20} \le \partial_\rho^- e(1, g) \le \partial_\rho^+ e(1, g) \le -2g + 1.$$

*(c) Mesoscopic one-body coherence.* For all $g > 0$ and all $r \ge 0$, $G_g^-(r) \ge 1 - r^2(1 - G_g^-(1))$. Furthermore, there exist absolute constants $g_2 \ge 2$, $C < \infty$, and $c > 0$ such that for all $g \ge g_2$ and all $r \ge 0$,
$$G_g^-(r) \ge 1 - C \frac{(r^2 + g^{6/5})\ln g}{g^{8/5}}, \tag{15}$$
and in particular $G_g^-(r) \ge 3/4$ for all integers $0 \le r \le c\, g^{4/5} (\ln g)^{-1/2}$.

**Theorem 3 (Coherence-to-gap bound and weak-coupling decay of $\Delta_c(g)$; unconditional).**
For an integer $R \ge 2$, define the normalized envelope $u_R(j) := \sqrt{\frac{8}{3(R+1)}} \sin^2\!\bigl(\frac{\pi j}{R+1}\bigr)$ for $j \in \{1, \dots, R\}$, and set $M_R^-(g) := \sum_{i,j=1}^R u_R(i) u_R(j) G_g^-(|i - j|)$.

*(a)* For every $g > 0$, every integer $R \ge 16$, and every $\kappa \in (0, 1]$ with $\kappa R \ge 16$, if $M_R^-(g) \ge \kappa R$, then
$$\Delta_c(g) \le \frac{2 \times 10^6}{\kappa^{7/2}} \left(\frac{1}{R} + \frac{g}{R^3}\right). \tag{16}$$

*(b)* There exists an absolute constant $C < \infty$ such that for all $g \ge 2$,
$$\Delta_c(g) \le C\, g^{-4/5} \sqrt{\ln g} \qquad \text{and} \qquad \limsup_{L \to \infty} \bigl(E_{L, L+1}(g) + E_{L, L-1}(g) - 2 E_{L, L}(g)\bigr) \le C\, g^{-4/5} \sqrt{\ln g}. \tag{17}$$

**Theorem 4 (Structural reductions; unconditional).**

*(a) Upper semicontinuity and finite-size energy bound.* The function $g \mapsto \Delta_c(g)$ is upper semicontinuous on $(0, \infty)$ and satisfies $0 \le \Delta_c(g) \le 1$ for all $g > 0$. Whenever $\Delta_c(g) > 0$ and $L \ge \max(3, 8g/\Delta_c(g))$,
$$L e(1, g) - 2g \le E_{L, L}(g) \le L e(1, g) + 2g + \frac{16g}{\Delta_c(g)}. \tag{18}$$

*(b) $L^1$ height localization in any gapped phase.* Writing $N_{[1,R]} := \sum_{j=1}^R n_j$, for every $g > 0$ and every integer $R \ge 1$,
$$\Delta_c(g)\, \limsup_{L \to \infty} \langle \Psi_L(g), |N_{[1,R]} - R| \Psi_L(g) \rangle \le 4g\, G_g^+(1) \le 4g. \tag{19}$$
In particular, if $\sup_{R \ge 1} \limsup_{L \to \infty} \langle \Psi_L(g), |N_{[1,R]} - R| \Psi_L(g) \rangle = \infty$, then $\Delta_c(g) = 0$.

*(c) Quasi-long-range order implies vanishing thermodynamic charge gap.* Whenever $\Delta_c(g) > 0$, for every integer $R \ge 1$ with $4R \ge \pi\sqrt{g}$,
$$\limsup_{L \to \infty} \sum_{r=0}^{R} G_L(r) \le 5\left[2\sqrt{2R}\left(\frac{32\sqrt{2}}{\Delta_c(g)} + \frac{32\sqrt{10g}}{\Delta_c(g)^{3/2}}\right) + \frac{8g}{\Delta_c(g)}\right], \tag{20}$$
while for $1 \le R < \frac{\pi}{4}\sqrt{g}$, $\limsup_{L\to\infty} \sum_{r=0}^R G_L(r) \le \sqrt{\pi}\, g^{1/4} \sqrt{R}$. Consequently, in the exact order of limits ($L \to \infty$ before $R \to \infty$), if there exist $c > 0$, $\eta < 1/2$, and $r_0 \ge 1$ such that $G_g^-(r) \ge c r^{-\eta}$ for all $r \ge r_0$, then $\Delta_c(g) = 0$. In particular, the correlation lower bound in Milestone 2 ($\eta_g < 1/4$) automatically implies $\Delta_c(g) = 0$ (Milestone 1), and if $g_c < \infty$ and $\eta(g_c)$ exists with $\eta(g_c) < 1/2$ (in particular $\eta(g_c) = 1/4$), then $\Delta_c(g_c) = 0$ and $\lim_{g \to g_c} \Delta_c(g) = 0$. Finally, for any $g > 0$, if $\sum_{r=1}^\infty G_g^-(r) = \infty$, then $\limsup_{L \to \infty} (E_{L, L+1}(g) + E_{L, L-1}(g) - 2 E_{L, L}(g)) \le 0$.

**Theorem 5 (Zero-temperature imaginary-time McBryan–Spencer bound; conditional).**
Fix $g > 0$. Assume there exist $\chi_* > 0$, $\delta > 0$, and $L_0 \ge 3$ such that for all $L \ge L_0$ and all $v \in \mathbb{R}^L$ with $\sum_{j=1}^L v_j = 0$ and $\|v\|_2 \le \delta$,
$$\lambda_{\min}\!\left(H_L(g)\big|_{\mathcal{H}_{L,L}} - \sum_{j=1}^{L} v_j (n_j - 1)\right) \ge E_{L,L}(g) - \frac{\chi_*}{2} \sum_{j=1}^{L} v_j^2. \tag{21}$$
Then there exists a finite constant $C = C(g, \chi_*, \delta)$ such that for all $r \ge 1$,
$$G_g^+(r) \le C\, r^{-\frac{1}{2\pi\sqrt{2g\chi_*}}}. \tag{22}$$

### 1.4. Context and relation to prior work

All references below are cited strictly for context; none of their theorems is used in our proofs.

- *Strong coupling.* For the generalized hard-core Bose–Hubbard model with occupations truncated to $n_j \in \{0, 1, 2\}$, Fernández, Fröhlich, and Ueltschi [FFU06, Theorem 1.2] proved a $\rho = 1$ Mott phase for $0 < \mu < U/4$ and $t < \frac{\mu}{2d} - \mathrm{const}\, t^2/U$ (with $\mathrm{const} \le 2^{11} d$) using non-overlapping oriented space-time loops. For unbounded-interaction open chains, Del Vecchio, Fröhlich, Pizzo, and Rossi [DFPR20, Section 1.2] proved a unique ground state and uniform spectral gap $\ge 1/2$ for $|t| < t_0$ with an inexplicit $t_0 > 0$. In the half-filled single-band fermionic Hubbard model on arbitrary graphs, Grover [Gro26] (unrefereed preprint) proved an explicit Mott-gap lower bound by a Peierls-type bound on closed space-time charge trajectories winding around the thermal circle. Theorem 1 handles the untruncated bosonic model ($n_j \in \mathbb{Z}_{\ge 0}$) directly via a forward-gauge identity and a uniform excess-strand pairing whose loop-deletion weight ratio is strictly bounded by $1$ because $x \mapsto x/(x-1)$ decreases on $(1, \infty)$. It recovers the entire Gutzwiller mean-field lobe $g < g_{\mathrm{MF}} \approx 0.085786$ with no truncation, pushes past it to $0.0921$ analytically and $1000/9387 > 0.1065$ with computer assistance (about $24\%$ above $g_{\mathrm{MF}}$; for comparison, DMRG on the constrained model with $n_b = 5$ estimates $t_c = 0.305 \pm 0.001$ [EFG11]), and proves the exact leading asymptotics (11)–(12).
- *Weak coupling.* On three-dimensional Bravais lattices in the dilute limit $\rho \to 0$, Mokrzański, Napiórkowski, and Wojtkiewicz [MNW26] (unrefereed preprint) proved the leading-order energy density $4\pi a \rho^2(1 + O(\rho^{1/6}))$. Theorem 2 establishes the two-term Bogoliubov expansion in one dimension at fixed density as $g \to \infty$, matching the expected 1D Bogoliubov correction $-\frac{\sqrt{2}}{3\pi}\rho^{3/2} g^{-1/2}$, without $c$-number substitution or particle-number localization. Note that $\Delta_c(g) \le C g^{-4/5}\sqrt{\ln g}$ in Theorem 3(b) improves upon both the $O(g^{-1/2})$ bound from Theorem 2(b) and the $O(g^{-3/4})$ bound that follows from combining (16) with the elementary triangle-inequality coherence length $r \sim g^{3/4}$ from (14).
- *Charge gap, correlations, and height functions.* Tasaki and Watanabe [TW21, Eq. (10)] bound the finite-size charge gap $\Delta_N$ using $\langle \hat O^\dagger \hat O \rangle_N$, and in [TW21, Supplemental Material, Theorem A.1] bound the thermodynamic inverse compressibility assuming full off-diagonal long-range order (ODLRO) across all ground states in a density interval $[\rho_0, \rho_1]$. Our Lemma 2.2(d) cancels the $-2g$ hopping shift in the finite-size bound for $\hat b_0$ and retains the nonnegative term $A_L$, while Theorem 4(c) requires only the unit-filling ground state $\Psi_L(g)$ and only quasi-long-range order with $\eta < 1/2$ (in the exact $L \to \infty$ before $R \to \infty$ order) to force the thermodynamic gap $\Delta_c(g)$ to vanish. In the classical two-dimensional setting, Lammers [Lam21] proved delocalization of integer-valued height functions on cubic planar graphs for convex symmetric excited nearest-neighbor potentials, and Durand and Lammers [DL26] (unrefereed preprint) linked the 2D XY mass to the zero-slope corner of the dual height-function surface tension. Theorem 4(b) is the one-sided quantum analogue relating $\Delta_c(g)$ to $L^1$ height fluctuations; Remark 6.1 records why the Bose–Hubbard height function lacks the symmetry and Holley lattice condition of [Lam21].
- *Correlation upper bounds.* Stachura, Pusz, and Wojtkiewicz [SPW20] ruled out Bose–Einstein condensation in the Bose–Hubbard model in dimensions $1$ and $2$ at any nonzero temperature. At zero temperature, Bolina and Parreira [BP99] derived a McBryan–Spencer bound for a 1D chain of quantum rotators in the Villain approximation, and Koma [Kom05] proved stretched-exponential decay of zero-temperature correlations for gapped $U(1)$-symmetric lattice spin and electron systems in dimensions $D < 2$. Theorem 5 gives a conditional zero-temperature algebraic upper bound for the untruncated Bose–Hubbard chain; as $\chi_* \to 1$ at weak coupling, the exponent $(2\pi\sqrt{2g\chi_*})^{-1}$ matches the Bogoliubov prediction $\eta \approx (2\pi\sqrt{2g})^{-1}$ (and if $2g\chi_* \le 1/\pi^2$ it would give $\eta \ge 1/2$, whereas establishing (21) itself remains open, as discussed in Section 7).

---

## 2. Thermodynamic-Limit Foundations and Elementary Inequalities

Throughout, for $L \ge 1$ and $h > 0$, define the Neumann-shifted kinetic operator on $\{1, \dots, L\}$ by
$$T_L^{\mathrm{Neu}}(h) := h \sum_{j=1}^{L-1} (b_j^\dagger - b_{j+1}^\dagger)(b_j - b_{j+1}) \ge 0$$
(empty sum for $L = 1$). Since $(b_i^\dagger \mp b_j^\dagger)(b_i \mp b_j) = n_i + n_j \mp (b_i^\dagger b_j + b_j^\dagger b_i) \ge 0$, we have $\pm(b_i^\dagger b_j + b_j^\dagger b_i) \le n_i + n_j$,
$$H_L(g) + 2g\hat N = g \sum_{j=1}^{L} (b_j^\dagger - b_{j+1}^\dagger)(b_j - b_{j+1}) + V_L \ge V_L \ge 0 \qquad (L \ge 3), \tag{23}$$
and, for every $L \ge 1$ (including $L = 1$, where $n_1 + n_L = 2n_1$),
$$H_L^\circ(g) + 2g\hat N = T_L^{\mathrm{Neu}}(g) + g(n_1 + n_L) + V_L \ge T_L^{\mathrm{Neu}}(g) + V_L \ge V_L \ge 0. \tag{24}$$
On $\mathcal{H}_{L,N}$, Cauchy–Schwarz gives $\sum_{j=1}^L n_j^2 \ge N^2/L$, so $V_L \ge \frac{N^2}{2L} - \frac{N}{2}$ for all $L \ge 1$ and $N \ge 0$.

For every $g > 0$, $N \ge 0$, and $L \ge 1$ (resp. $L \ge 3$), in the orthonormal occupation basis $\{|\mathbf{n}\rangle : \mathbf{n} \in \mathbb{Z}_{\ge 0}^L,\, \sum_j n_j = N\}$, the matrix $M I - H_L^\circ(g)$ (resp. $M I - H_L(g)$) is real, symmetric, entrywise nonnegative for sufficiently large $M$, and irreducible (for $N = 0$ or $L = 1$ the dimension is $1$; otherwise every $\mathbf{n}$ reaches $(N, 0, \dots, 0)$ by moving bosons left one site at a time). By the Perron–Frobenius theorem, $E_{L,N}^\circ(g)$ and $E_{L,N}(g)$ are simple eigenvalues with unique normalized strictly positive eigenvectors $\Psi_{L,N}^\circ(g)$ and $\Psi_{L,N}(g)$; we set $\Psi_L(g) := \Psi_{L,L}(g)$. By uniqueness and invariance of $H_L(g)$ under cyclic translations and reflection $j \mapsto L + 1 - j$, $\Psi_{L,N}(g)$ is real, translation-invariant, and reflection-invariant. Setting $G_{L,N}(r; g) := \langle \Psi_{L,N}(g), b_0^\dagger b_r \Psi_{L,N}(g) \rangle$, we have $G_{L,N}(0; g) = N/L$, $G_{L,N}(r; g) = G_{L,N}(L - r; g) \ge 0$ (strictly positive for $N \ge 1$), and by Cauchy–Schwarz $G_{L,N}(r; g) \le \|b_0 \Psi_{L,N}\| \|b_r \Psi_{L,N}\| = N/L$.

Because $E_{L,N}(g) = \min_{\|\psi\|=1} \langle \psi, H_L(g) \psi \rangle$ is a minimum of affine functions on a finite-dimensional space, $g \mapsto E_{L,N}(g)$ is concave and continuous on $[0, \infty)$ (likewise $E_{L,N}^\circ(g)$). Since $E_{L,N}(g)$ is simple for every $g > 0$, it is continuously differentiable on $(0, \infty)$ with Hellmann–Feynman derivative
$$E'_{L,N}(g) = \left\langle \Psi_{L,N}(g), \frac{d H_L}{dg} \Psi_{L,N}(g) \right\rangle = -2L\, G_{L,N}(1; g) \le 0. \tag{25}$$
Also $E_{L,L}(0) = 0$ (attained at $|1, \dots, 1\rangle$), $E_{L,L+1}(0) = 1$ (attained at $|2, 1, \dots, 1\rangle$), and $E_{L,L-1}(0) = 0$ (attained at $|0, 1, \dots, 1\rangle$).

**Proposition 2.1 (Thermodynamic limit, convexity, and grand-canonical cutting).**
Fix $g > 0$.

*(a)* For all $L_1, L_2 \ge 1$ and $N_1, N_2 \ge 0$, $E_{L_1+L_2, N_1+N_2}^\circ(g) \le E_{L_1, N_1}^\circ(g) + E_{L_2, N_2}^\circ(g)$. For every $\rho = p/q \in \mathbb{Q}_{\ge 0}$, the limit (3) exists, equals $\inf_{k \ge 1} E_{kq, kp}^\circ(g)/(kq)$, is finite, and is independent of the representation $p/q$. In particular, $E_{L,N}^\circ(g) \ge L e(N/L, g)$ for all $L \ge 1$ and $N \ge 0$.

*(b)* For all $L \ge 3$ and $N \ge 0$,
$$E_{L,N}(g) \le E_{L,N}^\circ(g) \le E_{L,N}(g) + 2g\, G_{L,N}(1; g) \le E_{L,N}(g) + 2g \frac{N}{L}. \tag{26}$$
Hence $E_{L,N}(g) \ge L e(N/L, g) - 2g N/L$, and $\lim_{k \to \infty} E_{kq, kp}(g)/(kq) = e(p/q, g)$ for every $p/q \in \mathbb{Q}_{\ge 0}$.

*(c)* The function $\rho \mapsto e(\rho, g)$ is convex on $\mathbb{Q}_{\ge 0}$. At every $\rho \in \mathbb{Q}_{>0}$, the one-sided derivatives $\partial_\rho^- e(\rho, g) \le \partial_\rho^+ e(\rho, g)$ along $\mathbb{Q}_{\ge 0}$ exist and are finite, and for every $\mu \in [\partial_\rho^- e(\rho, g), \partial_\rho^+ e(\rho, g)]$ and $\rho' \in \mathbb{Q}_{\ge 0}$, $e(\rho', g) \ge e(\rho, g) + \mu(\rho' - \rho)$. Setting $\bar\mu(g) := \frac{1}{2}(\partial_\rho^+ e(1, g) + \partial_\rho^- e(1, g))$, we have for all $\rho' \in \mathbb{Q}_{\ge 0}$,
$$e(\rho', g) - \bar\mu(g) \rho' \ge e(1, g) - \bar\mu(g) + \frac{\Delta_c(g)}{2} |\rho' - 1|. \tag{27}$$

*(d)* For each $\rho \in \mathbb{Q}_{\ge 0}$, $g \mapsto e(\rho, g)$ is concave and continuous on $(0, \infty)$. Moreover,
$$\Delta_c(g) = \inf_{\delta \in \mathbb{Q} \cap (0, 1)} \frac{e(1 + \delta, g) + e(1 - \delta, g) - 2 e(1, g)}{\delta},$$
so $g \mapsto \Delta_c(g)$ is upper semicontinuous on $(0, \infty)$.

*(e)* For every $L \ge 3$ and $\mu \in \mathbb{R}$, the infima $E_L^{\mathrm{GC}}(\mu) := \inf_{N \ge 0} (E_{L,N}(g) - \mu N)$ and $E_L^{\circ,\mathrm{GC}}(\mu) := \inf_{N \ge 0} (E_{L,N}^\circ(g) - \mu N)$ are attained and satisfy
$$E_L^{\mathrm{GC}}(\mu) \le E_L^{\circ,\mathrm{GC}}(\mu) \le L\bigl(e(1, g) - \mu\bigr) + 2g\, G_g^+(1) \le L\bigl(e(1, g) - \mu\bigr) + 2g. \tag{28}$$

*Proof.* (a) Testing $H_{L_1+L_2}^\circ(g)$ on $\Psi_{L_1, N_1}^\circ \otimes \Psi_{L_2, N_2}^\circ \in \mathcal{H}_{L_1+L_2, N_1+N_2}$ yields subadditivity, since the connecting bond $-g(b_{L_1}^\dagger b_{L_1+1} + b_{L_1+1}^\dagger b_{L_1})$ changes the particle number of each factor and therefore has zero expectation. For $p \ge 0$ and $q \ge 1$, $a_k := E_{kq, kp}^\circ(g)$ is subadditive and satisfies $a_k/(kq) \ge -2g p/q$ by (24), so Fekete's lemma gives $\lim_{k\to\infty} a_k/(kq) = \inf_{k \ge 1} a_k/(kq) \in [-2g p/q, \infty)$. If $p/q = p'/q'$, passing to the subsequences $k = m q'$ and $k' = m q$ gives the same sequence $E_{mqq', mpq'}^\circ(g)/(mqq')$, so the limit depends only on $\rho$. Taking $q = L$, $p = N$, and $k = 1$ gives $E_{L,N}^\circ(g) \ge L e(N/L, g)$.

(b) Since $\Psi_{L,N}^\circ$ has strictly positive occupation-basis entries and $b_L^\dagger b_1 + b_1^\dagger b_L$ is entrywise nonnegative, $E_{L,N}(g) \le \langle \Psi_{L,N}^\circ, H_L(g) \Psi_{L,N}^\circ \rangle \le E_{L,N}^\circ(g)$. Conversely, $E_{L,N}^\circ(g) \le \langle \Psi_{L,N}, H_L^\circ(g) \Psi_{L,N} \rangle = E_{L,N}(g) + 2g G_{L,N}(1; g) \le E_{L,N}(g) + 2g N/L$. Combining with (a) gives $E_{L,N}(g) \ge L e(N/L, g) - 2g N/L$, and dividing by $kq$ for $L = kq \ge 3$, $N = kp$ yields $\lim_{k\to\infty} E_{kq, kp}(g)/(kq) = e(p/q, g)$.

(c) For $\rho_1 = p_1/q$, $\rho_2 = p_2/q \in \mathbb{Q}_{\ge 0}$ and $\lambda = a/b \in \mathbb{Q} \cap [0, 1]$ ($b \ge 1$), repeated subadditivity gives $E_{kbq, k(ap_1 + (b-a)p_2)}^\circ \le a E_{kq, kp_1}^\circ + (b - a) E_{kq, kp_2}^\circ$; dividing by $kbq$ and sending $k \to \infty$ gives convexity on $\mathbb{Q}_{\ge 0}$. Therefore, for any $\rho_1 < \rho_2 < \rho_3$ in $\mathbb{Q}_{\ge 0}$,
$$\frac{e(\rho_2, g) - e(\rho_1, g)}{\rho_2 - \rho_1} \le \frac{e(\rho_3, g) - e(\rho_1, g)}{\rho_3 - \rho_1} \le \frac{e(\rho_3, g) - e(\rho_2, g)}{\rho_3 - \rho_2}.$$
Hence for $\rho \in \mathbb{Q}_{>0}$, $\partial_\rho^- e(\rho, g) = \sup_{\rho' \in \mathbb{Q} \cap [0, \rho)} \frac{e(\rho, g) - e(\rho', g)}{\rho - \rho'}$ and $\partial_\rho^+ e(\rho, g) = \inf_{\rho' \in \mathbb{Q} \cap (\rho, \infty)} \frac{e(\rho', g) - e(\rho, g)}{\rho' - \rho}$ are finite (bounded by the slopes to $0$ and $\rho + 1$) and satisfy $\partial_\rho^- e(\rho, g) \le \partial_\rho^+ e(\rho, g)$. The subgradient inequality follows immediately. At $\rho = 1$, applying it with $\mu = \partial_\rho^+ e(1, g) = \bar\mu + \Delta_c/2$ for $\rho' \ge 1$ and $\mu = \partial_\rho^- e(1, g) = \bar\mu - \Delta_c/2$ for $\rho' \le 1$ yields (27).

(d) As a pointwise infimum of concave functions of $g > 0$, $e(\rho, \cdot)$ is concave and finite on $(0, \infty)$, hence continuous on $(0, \infty)$. By monotonicity of the one-sided difference quotients, $\delta \mapsto \frac{e(1+\delta, g) - e(1, g)}{\delta}$ and $\delta \mapsto -\frac{e(1, g) - e(1-\delta, g)}{\delta}$ are both nondecreasing on $\mathbb{Q} \cap (0, 1)$, so their sum decreases to $\Delta_c(g)$ as $\delta \downarrow 0$ and equals its infimum over $\delta \in \mathbb{Q} \cap (0, 1)$. Being a pointwise infimum of continuous functions, $\Delta_c$ is upper semicontinuous on $(0, \infty)$.

(e) By (23) and (26), $E_{L,N}^\circ(g) \ge E_{L,N}(g) \ge \frac{N^2}{2L} - (2g + \frac{1}{2})N$, so $E_{L,N}(g) - \mu N \to +\infty$ as $N \to \infty$ and both infima are attained, with $E_L^{\mathrm{GC}}(\mu) \le E_L^{\circ,\mathrm{GC}}(\mu)$. For any integer $m \ge 1$, partition $C_{mL}$ into $m$ contiguous blocks $B_s = \{(s-1)L + 1, \dots, sL\}$ by removing the $m$ distinct bonds $\{sL, sL + 1\}$ (indices modulo $mL$). On $\mathcal{H}_{mL, mL}$, each $H_{B_s}^\circ(g) - \mu N_{B_s}$ commutes with $N_{B_s}$ and is therefore bounded below by $E_L^{\circ,\mathrm{GC}}(\mu) I$. Evaluating on $\Psi_{mL}(g)$ gives
$$m E_L^{\circ,\mathrm{GC}}(\mu) \le E_{mL, mL}(g) - \mu m L + 2 m g\, G_{mL}(1).$$
Dividing by $m$ and taking $\limsup_{m \to \infty}$ yields (28), since $G_g^+(1) \le 1$. $\square$

**Lemma 2.2 (First-quantized bounds, canonical-to-grand-canonical comparison, and ring gap).**
Fix $g > 0$ and $L \ge 3$.

*(a)* For all $N \ge 0$, $E_{L,N}(g) \le -2gN + \frac{N(N-1)}{2L}$. In $\Psi_L(g)$, we have $\langle n_0(n_0 - 1) \rangle \le 1$, $\langle (n_0 - 1)^2 \rangle = \langle n_0(n_0 - 1) \rangle$, $\langle n_0^2 \rangle \le 2$, $1 - G_L(1) \le \frac{1}{4g}$, $\langle \mathbf{1}_{n_0 = 0} \rangle \le \frac{1}{2}\langle n_0(n_0 - 1) \rangle$, and for every subset $B \subset \mathbb{Z}/L\mathbb{Z}$ of cardinality $R$, $\langle N_B^2 \rangle \le 2 R^2$ (where $N_B := \sum_{j \in B} n_j$). Moreover, $1 - G_L(r) \le r^2 (1 - G_L(1))$ for all $r \ge 0$.

*(b)* We have $E_{L, N+1}(g) - E_{L, N}(g) \le -2g + N/L$ for all $N \ge 0$, and $E_{L, N-1}(g) - E_{L, N}(g) \le 2g$ for all $N \ge 1$. In the thermodynamic limit,
$$-2g \le e(1, g) + \frac{1}{2} \limsup_{L' \to \infty} \langle \Psi_{L'}(g), n_0(n_0 - 1) \Psi_{L'}(g) \rangle \le \partial_\rho^- e(1, g) \le \partial_\rho^+ e(1, g) \le -2g + 1, \tag{29}$$
and in particular $0 \le \Delta_c(g) \le 1 - (e(1, g) + 2g) - \frac{1}{2}\limsup_{L'\to\infty} \langle \Psi_{L'}(g), n_0(n_0 - 1) \Psi_{L'}(g) \rangle \le 1$.

*(c)* If $\Delta_c(g) > 0$ and $L \ge \max(3, 8g/\Delta_c(g))$, then (18) holds and, for all $N \ge 0$,
$$\bigl(E_{L,N}(g) - \bar\mu(g) N\bigr) - \bigl(E_{L,L}(g) - \bar\mu(g) L\bigr) \ge \frac{\Delta_c(g)}{4} |N - L| - \left(4g + \frac{16g}{\Delta_c(g)}\right). \tag{30}$$

*(d)* Set $M_L := \sum_{r=0}^{L-1} G_L(r) \ge 1$ and $A_L := \frac{1}{L} \sum_{i,j=1}^L \langle \Psi_L(g), b_i^\dagger n_j b_j \Psi_L(g) \rangle \ge 0$. Then $A_L \ge G_L(1) - \langle \Psi_L(g), \mathbf{1}_{n_0 = 0} \Psi_L(g) \rangle$ and
$$E_{L, L+1}(g) + E_{L, L-1}(g) - 2 E_{L, L}(g) \le \frac{2 M_L - A_L}{M_L (M_L + 1)} \le \frac{2}{M_L + 1}. \tag{31}$$

*Proof.* (a)–(b) For $N \ge 1$, consider on the full (unsymmetrized) space $\ell^2((\mathbb{Z}/L\mathbb{Z})^N)$ the operator
$$h_L^{(N)} := -g \sum_{a=1}^{N} \sum_{\sigma \in \{-1, +1\}} S_{a, \sigma} + \sum_{1 \le a < b \le N} \mathbf{1}_{x_a = x_b},$$
where $(S_{a,\sigma}\Phi)(x) = \Phi(x + \sigma e_a)$. Mapping $|\mathbf{n}\rangle \mapsto \Phi_{\mathbf{n}}(x) := \bigl(\frac{\prod_j n_j!}{N!}\bigr)^{1/2} \mathbf{1}_{\mathrm{occ}(x) = \mathbf{n}}$ is a unitary isomorphism from $\mathcal{H}_{L,N}$ onto the symmetric subspace $\ell^2_{\mathrm{sym}}((\mathbb{Z}/L\mathbb{Z})^N)$ intertwining $H_L(g)|_{\mathcal{H}_{L,N}}$ with $h_L^{(N)}$ (for $\mathbf{n}' = \mathbf{n} - e_u + e_v$ with $u \sim v$, there are $\frac{N!}{\prod_j n_j!} n_u$ pairs $(x, a)$ with $\mathrm{occ}(x) = \mathbf{n}$ and $x_a = u$, giving matrix element $-g n_u \sqrt{(n_v+1)/n_u} = -g\sqrt{n_u(n_v+1)}$, while $\sum_{a<b} \mathbf{1}_{x_a = x_b} = \frac{1}{2}\sum_j n_j(n_j-1)$). Since $M I - h_L^{(N)}$ is entrywise nonnegative and irreducible on all of $\ell^2((\mathbb{Z}/L\mathbb{Z})^N)$ for large $M$ and commutes with all coordinate permutations, its unique Perron–Frobenius ground state $\Phi_{L,N}$ is symmetric. Therefore $E_{L,N}(g) = \min_{\|\Phi\|_2 = 1} \langle \Phi, h_L^{(N)} \Phi \rangle$ over all $\Phi \in \ell^2((\mathbb{Z}/L\mathbb{Z})^N)$.

Testing with $\Phi \equiv L^{-N/2}$ gives $E_{L,N}(g) \le -2gN + \binom{N}{2}/L = -2gN + \frac{N(N-1)}{2L}$ (also trivial at $N = 0$). At $N = L$, by (23) and translation invariance,
$$2g(1 - G_L(1)) + \frac{1}{2}\langle n_0(n_0 - 1) \rangle = \frac{E_{L,L}(g)}{L} + 2g \le \frac{L - 1}{2L} < \frac{1}{2},$$
giving $\langle n_0(n_0 - 1) \rangle \le 1$ and $1 - G_L(1) \le \frac{1}{4g}$. Since $\langle n_0 \rangle = 1$, $\langle (n_0 - 1)^2 \rangle = \langle n_0(n_0 - 1) \rangle$ and $\langle n_0^2 \rangle = \langle n_0(n_0 - 1) \rangle + 1 \le 2$. For every $n \in \mathbb{Z}_{\ge 0}$, $\mathbf{1}_{n=0} + (n - 1) \le \frac{1}{2} n(n - 1)$ (both sides vanish at $n = 0, 1$, and $1 \le n/2$ for $n \ge 2$); taking expectations gives $\langle \mathbf{1}_{n_0 = 0} \rangle \le \frac{1}{2}\langle n_0(n_0 - 1) \rangle$. For $|B| = R$, Cauchy–Schwarz gives $N_B^2 \le R \sum_{j \in B} n_j^2$, so $\langle N_B^2 \rangle \le 2 R^2$. For $r \ge 0$, $2(1 - G_L(r)) = \|(b_r - b_0)\Psi_L\|^2 \le \bigl(\sum_{j=0}^{r-1} \|(b_{j+1} - b_j)\Psi_L\|\bigr)^2 = 2 r^2 (1 - G_L(1))$.

For $N \ge 1$, testing $h_L^{(N+1)}$ on $\Phi(x_1, \dots, x_{N+1}) = \Phi_{L,N}(x_1, \dots, x_N) L^{-1/2}$ gives $E_{L, N+1}(g) \le E_{L,N}(g) - 2g + \sum_{a=1}^N L^{-1} = E_{L,N}(g) - 2g + N/L$; for $N = 0$, $E_{L,1}(g) = -2g$ and $E_{L,0}(g) = 0$. For $N = 1$, $E_{L,0} - E_{L,1} = 2g$. For $N \ge 2$ and $1 \le k \le N - 1$, let $K_{L,N} := \langle \Phi_{L,N}, \sum_{a=1}^N g(2 - S_{a,1} - S_{a,-1}) \Phi_{L,N} \rangle \ge 0$ and $W_{L,N} := \langle \Phi_{L,N}, \sum_{a<b} \mathbf{1}_{x_a = x_b} \Phi_{L,N} \rangle \ge 0$, so $E_{L,N} + 2gN = K_{L,N} + W_{L,N}$. Since $h_L^{(N-k)}$ acting on the first $N - k$ coordinates satisfies $h_L^{(N-k)} \otimes I \ge E_{L, N-k} I$, symmetry of $\Phi_{L,N}$ yields
$$E_{L, N-k}(g) + 2g(N - k) \le \frac{N - k}{N} K_{L,N} + \frac{(N - k)(N - k - 1)}{N(N - 1)} W_{L,N}.$$
Taking $k = 1$ gives $E_{L, N-1} + 2g(N - 1) \le E_{L,N} + 2gN$, i.e., $E_{L, N-1} - E_{L,N} \le 2g$. Taking $N = L'$ and using $1 - \frac{(L'-k)(L'-k-1)}{L'(L'-1)} = \frac{k}{L'} + \frac{k(L'-k)}{L'(L'-1)}$ and $W_{L', L'} = \frac{L'}{2}\langle n_0(n_0 - 1) \rangle_{L'}$, we obtain
$$\frac{E_{L', L'} - E_{L', L'-k}}{k} \ge \frac{E_{L', L'}}{L'} + \frac{L' - k}{L' - 1} \cdot \frac{1}{2}\langle n_0(n_0 - 1) \rangle_{L'}.$$
Choose a sequence $L_j \to \infty$ along which $\langle n_0(n_0 - 1) \rangle_{L_j} \to \limsup_{L'\to\infty} \langle n_0(n_0 - 1) \rangle_{L'}$. For fixed $\delta \in (0, 1)$ and $j$ large enough that $k_j := \lfloor \delta L_j \rfloor \in \{1, \dots, L_j - 1\}$, Proposition 2.1(b)–(c) gives
$$\partial_\rho^- e(1, g) \ge \frac{L_j e(1, g) - L_j e(1 - k_j/L_j, g)}{k_j} \ge \frac{E_{L_j, L_j} - E_{L_j, L_j - k_j}}{k_j} + \frac{L_j e(1, g) - E_{L_j, L_j} - 2g}{k_j}.$$
Sending $j \to \infty$ (using $E_{L_j, L_j}/L_j \to e(1, g)$ and $k_j/L_j \to \delta$) and then $\delta \downarrow 0$ yields the lower bound on $\partial_\rho^- e(1, g)$ in (29); also $e(1, g) \ge -2g$ by (24). For $\partial_\rho^+ e(1, g)$, let $\delta = p/q \in \mathbb{Q}_{>0}$, $L' = mq \ge 3$, $k = mp$; iterating the one-particle addition bound gives $E_{L', L'+k} - E_{L', L'} \le (-2g + 1)k + \frac{k(k-1)}{2L'}$. Dividing by $k$, sending $m \to \infty$, and then $\delta \downarrow 0$ gives $\partial_\rho^+ e(1, g) \le -2g + 1$.

(c) Write $\Delta = \Delta_c(g) > 0$ and $\bar\mu = \bar\mu(g) \in [-2g, -2g + 1]$. For every $N \ge 0$, Proposition 2.1(b)–(c) and $N \le L + |N - L|$ give
$$E_{L,N} - \bar\mu N \ge L(e(1, g) - \bar\mu) + \left(\frac{\Delta}{2} - \frac{2g}{L}\right)|N - L| - 2g \ge L(e(1, g) - \bar\mu) + \frac{\Delta}{4}|N - L| - 2g,$$
since $L \ge 8g/\Delta$. Let $N_* \ge 0$ attain $E_L^{\mathrm{GC}}(\bar\mu)$. Comparing with (28) gives $\frac{\Delta}{4}|N_* - L| \le 4g$, so $|N_* - L| \le 16g/\Delta$. By (b), if $N_* < L$, each step $N \to N + 1$ ($N < L$) satisfies $(E_{L, N+1} - E_{L,N}) - \bar\mu \le (-2g + 1) - (-2g) = 1$; if $N_* > L$, each step $N \to N - 1$ satisfies $(E_{L, N-1} - E_{L,N}) + \bar\mu \le 2g + (-2g + 1) = 1$. Thus
$$E_{L,L} - \bar\mu L \le E_{L, N_*} - \bar\mu N_* + |N_* - L| \le L(e(1, g) - \bar\mu) + 2g + \frac{16g}{\Delta}.$$
Together with $E_{L,L} \ge L e(1, g) - 2g$ this proves (18), and subtracting it from the lower bound on $E_{L,N} - \bar\mu N$ proves (30).

(d) Let $\hat b_0 := L^{-1/2}\sum_{j=1}^L b_j$, so $[\hat b_0, \hat b_0^\dagger] = 1$, $\|\hat b_0 \Psi_L\|^2 = M_L \ge G_L(0) = 1$, and $\|\hat b_0^\dagger \Psi_L\|^2 = M_L + 1$. Since $[V_L, b_j^\dagger] = b_j^\dagger n_j$ and $[V_L, b_j] = -n_j b_j$, we have $[H_L, \hat b_0] = 2g \hat b_0 - L^{-1/2}\sum_j n_j b_j$ and $[H_L, \hat b_0^\dagger] = -2g \hat b_0^\dagger + L^{-1/2}\sum_j b_j^\dagger n_j$. Because $H_L \Psi_L = E_{L,L} \Psi_L$ and $\Psi_L$ is real and strictly positive, $A_L \ge 0$ (each $b_i^\dagger n_j b_j$ is entrywise nonnegative) and
$$\langle \hat b_0 \Psi_L, (H_L - E_{L,L}) \hat b_0 \Psi_L \rangle = \langle \Psi_L, \hat b_0^\dagger [H_L, \hat b_0] \Psi_L \rangle = 2g M_L - A_L.$$
Using $b_i b_j^\dagger n_j = (b_j^\dagger b_i + \delta_{ij}) n_j = 2 \delta_{ij} n_j + b_j^\dagger n_j b_i$ and $\langle n_j \rangle = 1$,
$$\langle \hat b_0^\dagger \Psi_L, (H_L - E_{L,L}) \hat b_0^\dagger \Psi_L \rangle = \langle \Psi_L, \hat b_0 [H_L, \hat b_0^\dagger] \Psi_L \rangle = -2g(M_L + 1) + 2 + A_L.$$
By the variational principle, $E_{L, L-1} - E_{L,L} \le 2g - \frac{A_L}{M_L}$ and $E_{L, L+1} - E_{L,L} \le -2g + \frac{2 + A_L}{M_L + 1}$; adding them gives (31).

Finally, write $\psi(\mathbf{n}) := \langle \mathbf{n} | \Psi_L \rangle > 0$ and $\mathbf{n}' := \mathbf{n} + e_0 - e_1$. In $G_L(1) = \sum_{\mathbf{n}: n_1 \ge 1} \psi(\mathbf{n}') \psi(\mathbf{n}) \sqrt{n_1(n_0 + 1)}$, split into three disjoint subsets: (i) $n_1 \ge 2$, where $1 \le n_1 - 1$, bounded by $\langle b_0^\dagger n_1 b_1 \rangle$; (ii) $n_1 = 1$ and $n_0 \ge 1$, where $n'_0 = n_0 + 1 \ge 2$ and $\mathbf{n} = \mathbf{n}' + e_1 - e_0$, bounded by $\langle b_1^\dagger n_0 b_0 \rangle = \langle b_0^\dagger n_{L-1} b_{L-1} \rangle$; and (iii) $n_1 = 1$ and $n_0 = 0$, where $\sqrt{n_1(n_0+1)} = 1$ and $\mathbf{n} \mapsto \mathbf{n}'$ is a bijection from $\{n_0 = 0, n_1 = 1\}$ onto $\{n_0 = 1, n_1 = 0\}$, so AM–GM gives at most $\frac{1}{2}(\langle \mathbf{1}_{n_0=0, n_1=1} \rangle + \langle \mathbf{1}_{n_0=1, n_1=0} \rangle) \le \langle \mathbf{1}_{n_0 = 0} \rangle$. Since $L \ge 3$, $1 \ne L - 1$, and by translation invariance and positivity $A_L = \sum_{r=0}^{L-1} \langle b_0^\dagger n_r b_r \rangle \ge \langle b_0^\dagger n_1 b_1 \rangle + \langle b_0^\dagger n_{L-1} b_{L-1} \rangle$, giving $A_L \ge G_L(1) - \langle \mathbf{1}_{n_0 = 0} \rangle$. $\square$

---

## 3. Proof of Theorem 1: Strong-Coupling Mott Phase

### 3.1. Dyson expansion, forward gauge, and uniform excess-strand pairing

Fix $L \ge 3$, $\Gamma \in \{P_L, C_L\}$ with vertex set $V(\Gamma) = \{1, \dots, L\}$ and directed edge set $\vec E(\Gamma) = \{(u, v) : u \sim v\}$ (since $L \ge 3$, $\Gamma$ is a simple graph of maximum degree $2$), $g > 0$, $\mu \in (0, 1)$, and $\beta > 0$. Write
$$H_\Gamma(\mu) := H_\Gamma(g) - \mu(\hat N - L) = D_\mu - g K, \qquad D_\mu := \sum_{j=1}^L V_\mu(n_j), \qquad K := \sum_{(u, v) \in \vec E(\Gamma)} b_v^\dagger b_u,$$
where $H_{P_L} := H_L^\circ$, $H_{C_L} := H_L$ (with lowest eigenvalues $E_{\Gamma, N}$ on $\mathcal{H}_{L,N}$), and $V_\mu(n) := \frac{1}{2} n(n - 1) - \mu(n - 1)$. Note that $V_\mu(0) = \mu > 0$, $V_\mu(1) = 0$, and $V_\mu(n) = (n - 1)(\frac{n}{2} - \mu) \ge 1 - \mu > 0$ for $n \ge 2$. Since $\dim \mathcal{H}_{L,N} = \binom{L+N-1}{N} \le (N + 1)^L$ and $H_\Gamma(\mu)|_{\mathcal{H}_{L,N}} \ge \frac{N^2}{2L} - (2g + \frac{1}{2} + \mu)N + \mu L$, the grand-canonical partition function
$$Z_\Gamma(\beta, \mu) := \sum_{N=0}^\infty Z_{\Gamma, N}(\beta, \mu), \qquad Z_{\Gamma, N}(\beta, \mu) := \mathrm{Tr}_{\mathcal{H}_{L,N}}\!\bigl(e^{-\beta H_\Gamma(\mu)}\bigr),$$
is finite, as is $\sum_{N=0}^\infty N Z_{\Gamma, N}(\beta, \mu)$. On each finite-dimensional sector $\mathcal{H}_{L,N}$, the Dyson series
$$e^{-\beta(D_\mu - g K)} = \sum_{M=0}^\infty g^M \int_{0 < t_1 < \dots < t_M < \beta} e^{-(\beta - t_M) D_\mu} K e^{-(t_M - t_{M-1}) D_\mu} \cdots K e^{-t_1 D_\mu}\, dt_1 \cdots dt_M$$
converges in operator norm (the $M$-th term has norm at most $(g \beta \|K|_{\mathcal{H}_{L,N}}\|)^M / M!$, since $D_\mu \ge 0$). Expanding each $K$ in the occupation basis and noting that every term is nonnegative, Tonelli's theorem gives
$$Z_\Gamma(\beta, \mu) = \sum_{\mathbf{n}(0) \in \mathbb{Z}_{\ge 0}^L} \sum_{M=0}^\infty \int_{0 < t_1 < \dots < t_M < \beta} \sum_{(u_1, v_1), \dots, (u_M, v_M) \in \vec E(\Gamma)} \mathbf{1}_{\omega \text{ valid}}\, W_\mu(\omega)\, dt_1 \cdots dt_M. \tag{32}$$
Here $\omega = (\mathbf{n}(0), \mathcal{H})$ with $\mathcal{H} = ((t_s, u_s, v_s))_{s=1}^M$ ($0 < t_1 < \dots < t_M < \beta$, $u_s \ne v_s$) defines a right-continuous piecewise-constant path $\mathbf{n} : [0, \beta) \to \mathbb{Z}^L$ jumping by $\mathbf{n}(t_s^+) = \mathbf{n}(t_s^-) - e_{u_s} + e_{v_s}$ at each $t_s$; $\omega$ is *valid* (periodic) if $n_{u_s}(t_s^-) \ge 1$ for every $s$ and $\mathbf{n}(\beta^-) = \mathbf{n}(0)$. Similarly, for $\Gamma = C_L$ and $1 \le r \le L - 1$, cyclicity of the trace gives $\mathrm{Tr}_{\mathcal{H}_{L,N}}(e^{-\beta H_{C_L}(\mu)} b_0^\dagger b_r) = \mathrm{Tr}_{\mathcal{H}_{L,N}}(e^{-(\beta/2) H_{C_L}(\mu)} b_0^\dagger b_r e^{-(\beta/2) H_{C_L}(\mu)})$. Expanding both exponentials gives the exact same representation (32) for $Z_{C_L}^{(r)}(\beta, \mu) := \sum_{N=0}^\infty \mathrm{Tr}_{\mathcal{H}_{L,N}}(e^{-\beta H_{C_L}(\mu)} b_0^\dagger b_r) < \infty$, except that $\omega$ includes $M$ ordinary hops with times in $(0, \beta) \setminus \{\beta/2\}$ together with one fixed *special hop* $s_* = (\beta/2, r, 0)$ (so $M + 1$ hops in total, carrying $g^M$ rather than $g^{M+1}$).

**Lemma 3.1 (Forward-gauge identity).**
For every valid periodic worldline $\omega$ with total hop list $\{(t_s, u_s, v_s)\}_{s=1}^{M_{\mathrm{tot}}}$ (including $s_*$ if present) and $M$ ordinary hops,
$$W_\mu(\omega) = g^M \left(\prod_{s=1}^{M_{\mathrm{tot}}} \sqrt{n_{u_s}(t_s^-) n_{v_s}(t_s^+)}\right) e^{-\int_0^\beta \sum_{j=1}^L V_\mu(n_j(\tau))\, d\tau} = g^M \left(\prod_{s=1}^{M_{\mathrm{tot}}} n_{u_s}(t_s^-)\right) e^{-\int_0^\beta \sum_{j=1}^L V_\mu(n_j(\tau))\, d\tau}.$$

*Proof.* At each hop $s$, since $u_s \ne v_s$, $\frac{\prod_j n_j(t_s^+)!}{\prod_j n_j(t_s^-)!} = \frac{n_{v_s}(t_s^+)}{n_{u_s}(t_s^-)}$. Multiplying over $s = 1, \dots, M_{\mathrm{tot}}$ telescopes to $\frac{\prod_j n_j(\beta^-)!}{\prod_j n_j(0)!} = 1$, so $\prod_s \sqrt{n_{v_s}(t_s^+)/n_{u_s}(t_s^-)} = 1$. $\square$

**Definition 3.2 (Uniform excess-strand pairing).**
Let $\omega$ be a valid periodic worldline (with or without $s_*$), and put $e_j(\tau) := \max(n_j(\tau) - 1, 0)$ and $h_j(\tau) := \mathbf{1}_{n_j(\tau) = 0}$. Construct a directed graph $\mathcal{G}(\omega, \sigma)$ with vertex set consisting of:
1. *forward slots* $(j, +, a)$ for $j \in V(\Gamma)$ and $a \in \{1, \dots, e_j(0)\}$;
2. *holon slots* $(j, -)$ for $j \in V(\Gamma)$ with $n_j(0) = 0$;
3. all *hops* $s = (t_s, u_s, v_s)$ of $\omega$ (including $s_*$ if present).

A *pairing* $\sigma$ is chosen by scanning $\tau$ from $0$ to $\beta$, maintaining at each site $j$ a set $\mathcal{A}_j(\tau)$ of active particle-strand origins, initialized to $\mathcal{A}_j(0) = \{(j, +, a) : 1 \le a \le e_j(0)\}$ (each born at time $0$):
- At each hop $s = (t_s, u_s, v_s)$ in increasing order of $t_s$:
  - if $n_{u_s}(t_s^-) \ge 2$, then $|\mathcal{A}_{u_s}(t_s^-)| = n_{u_s}(t_s^-) - 1 \ge 1$; pick one origin $y \in \mathcal{A}_{u_s}(t_s^-)$ uniformly at random, remove $y$ from $\mathcal{A}_{u_s}$, and add a forward (`+`) directed edge $y \to s$ at site $u_s$ covering $(\tau(y), t_s)$;
  - if $n_{v_s}(t_s^-) \ge 1$, insert $s$ (born at time $t_s$) into $\mathcal{A}_{v_s}$.
- At $\tau = \beta^-$, $|\mathcal{A}_j(\beta^-)| = e_j(\beta^-) = e_j(0)$; choose a bijection $\pi_j : \mathcal{A}_j(\beta^-) \to \{(j, +, a) : 1 \le a \le e_j(0)\}$ uniformly at random, and for each $y \in \mathcal{A}_j(\beta^-)$ add a forward (`+`) edge $y \to \pi_j(y)$ at site $j$ covering $(\tau(y), \beta)$.
- Deterministically, for each site $j$, each maximal connected component $(\tau_a, \tau_b)$ of $\{\tau \in (0, \beta) : n_j(\tau) = 0\}$ begins at $y_a$ (either $(j, -)$ if $\tau_a = 0$, or the unique hop departing $j$ at $\tau_a$ with $n_j(\tau_a^-) = 1$) and ends at $y_b$ (either $(j, -)$ if $\tau_b = \beta$, or the unique hop arriving at $j$ at $\tau_b$ with $n_j(\tau_b^-) = 0$); add a backward (`-`) directed edge $y_b \to y_a$ at site $j$ covering $(\tau_a, \tau_b)$.

Let $\Sigma(\omega)$ be the set of all such pairings $\sigma$. Every $\sigma \in \Sigma(\omega)$ has equal probability
$$p(\sigma \mid \omega) = \left(\prod_{s : n_{u_s}(t_s^-) \ge 2} \frac{1}{n_{u_s}(t_s^-) - 1}\right) \left(\prod_{j=1}^L \frac{1}{e_j(0)!}\right), \qquad \sum_{\sigma \in \Sigma(\omega)} p(\sigma \mid \omega) = 1. \tag{33}$$
Every vertex of $\mathcal{G}(\omega, \sigma)$ has in-degree $1$ and out-degree $1$: a hop $s = (t_s, u_s, v_s)$ receives one incoming `+` edge if $n_{u_s}(t_s^-) \ge 2$ and one incoming `-` edge if $n_{u_s}(t_s^-) = 1$, and emits one outgoing `+` edge if $n_{v_s}(t_s^-) \ge 1$ and one outgoing `-` edge if $n_{v_s}(t_s^-) = 0$; each forward slot has one outgoing `+` edge (from $\tau = 0$) and one incoming `+` edge (via $\pi_j$); each holon slot (since $n_j(0) = n_j(\beta^-) = 0$) has one incoming `-` edge (at $\tau = 0$) and one outgoing `-` edge (at $\tau = \beta$). Hence $\mathcal{G}(\omega, \sigma)$ decomposes into vertex-disjoint directed cycles $\gamma$.

For each cycle $\gamma$, let $c_+(\gamma)$ and $c_-(\gamma)$ be the numbers of forward and holon slots in $\gamma$, and define its winding number $w(\gamma) := c_+(\gamma) - c_-(\gamma) \in \mathbb{Z}$. Summing over all cycles gives
$$\sum_\gamma w(\gamma) = \sum_{j=1}^L \bigl(e_j(0) - h_j(0)\bigr) = \sum_{j=1}^L \bigl(n_j(0) - 1\bigr) = N - L.$$
Consequently, writing $x_+ := \max(x, 0)$,
$$(N - L)_+ \le \sum_{\gamma : w(\gamma) \ge 1} w(\gamma) \le \sum_{\gamma : w(\gamma) \ge 1} c_+(\gamma) = \sum_{x_0 \text{ fwd}} \mathbf{1}_{w(\gamma(x_0)) \ge 1}, \tag{34}$$
$$(L - N)_+ \le \sum_{\gamma : w(\gamma) \le -1} (-w(\gamma)) \le \sum_{\gamma : w(\gamma) \le -1} c_-(\gamma) = \sum_{x_0 \text{ hol}} \mathbf{1}_{w(\gamma(x_0)) \le -1}, \tag{35}$$
where $\gamma(x_0)$ denotes the unique cycle containing $x_0$.

### 3.2. Loop deletion and the two-point $\mu$-shift lemma

Consider a rooted cycle $(\gamma, x_0)$ of one of three types:
- `fwd` at $j_0 \in V(\Gamma)$ (no $s_*$): $x_0 = (j_0, +, a)$ for some $1 \le a \le e_{j_0}(0)$; set $\tau_0 := 0$, $j_{\mathrm{start}} = j_{\mathrm{end}} := j_0$.
- `hol` at $j_0 \in V(\Gamma)$ (no $s_*$): $x_0 = (j_0, -)$ (when $n_{j_0}(0) = 0$); set $\tau_0 := 0$, $j_{\mathrm{start}} = j_{\mathrm{end}} := j_0$.
- `spec` (on $C_L$, with $s_* = (\beta/2, r, 0)$, $1 \le r \le L - 1$): $x_0 = s_*$; set $\tau_0 := \beta/2$, $j_{\mathrm{start}} := 0$, $j_{\mathrm{end}} := r$.

Traverse $\gamma$ once starting at $x_0$, let $k \ge 0$ be the number of ordinary hops visited (in traversal order $s^{(1)}, \dots, s^{(k)}$), and concatenate consecutive edges across non-root slot vertices (which keep the same site and sign). This produces $k + 1$ maximal segments $i = 0, 1, \dots, k$ with sites $(j_0, \dots, j_k)$ ($j_0 = j_{\mathrm{start}}$, $j_k = j_{\mathrm{end}}$, and $(j_{i-1}, j_i) \in \vec E(\Gamma)$ for $1 \le i \le k$), signs $(s_0, \dots, s_k) \in \{+1, -1\}^{k+1}$ (with $s_0 = s_k = +1$ for `fwd` and $s_0 = s_k = -1$ for `hol`), and durations $(\ell_0, \dots, \ell_k) \in (0, \infty)^{k+1}$. Note that $s^{(i)}$ is a hop $j_{i-1} \to j_i$ and, for `spec`, $s_*$ is a hop $j_k = r \to 0 = j_0$ (so $k \ge d_L(0, r) \ge 1$, where $d_L$ is graph distance on $C_L$). Summing signed edge durations ($\tau_b - \tau_a$ for `+`, $\tau_a - \tau_b$ for `-`), hop times cancel, each forward slot contributes $+\beta$, and each holon slot contributes $-\beta$, so $\sum_{i=0}^k s_i \ell_i = w(\gamma)\beta$.

We call $\hat\gamma = (\text{type}, j_0, \dots, j_k; s_0, \dots, s_k; \ell_0, \dots, \ell_k)$ the *unlabeled trajectory* of $(\gamma, x_0)$. Define its unwrapped times $\tau_{i+1} := \tau_i + s_i \ell_i$ ($0 \le i \le k$) and open intervals $I_i := (\min(\tau_i, \tau_{i+1}), \max(\tau_i, \tau_{i+1}))$. For $\tau \in (0, \beta)$ not equal to any hop time $t^{(i)} := \tau_i \bmod \beta$ (or $\beta/2$ for `spec`), the wrapped multiplicities of $\hat\gamma$ at site $j$ are
$$r_j^\pm(\tau) := \sum_{\substack{0 \le i \le k \\ j_i = j,\, s_i = \pm 1}} \sum_{m \in \mathbb{Z}} \mathbf{1}_{I_i}(\tau + m\beta).$$
Call $\hat\gamma$ *admissible* if $t^{(1)}, \dots, t^{(k)}$ are pairwise distinct in $(0, \beta) \setminus \{\tau_0\}$ and, at all non-hop times $\tau \in (0, \beta)$ and all $j \in V(\Gamma)$, $r_j^-(\tau) \le 1$ and $r_j^+(\tau) r_j^-(\tau) = 0$. For admissible $\hat\gamma$, define
$$F_\mu(\hat\gamma) := g^k \left(\prod_{i \in \mathcal{J}} \kappa_i(\hat\gamma)\right) \exp\!\left(-\int_0^\beta \sum_{j=1}^L \left[r_j^+(\tau)(1 - \mu) + \frac{r_j^+(\tau)(r_j^+(\tau) - 1)}{2} + r_j^-(\tau)\mu\right] d\tau\right), \tag{36}$$
where $\mathcal{J} = \{0, \dots, k - 1\}$ for `fwd`/`hol` and $\mathcal{J} = \{0, \dots, k\}$ for `spec`, and $\kappa_i(\hat\gamma) := 1$ if $s_i = -1$, while $\kappa_i(\hat\gamma) := \frac{r + 1}{r}$ with $r = r_{j_i}^+(t^{(i+1)-}) \ge 1$ if $s_i = +1$ (setting $t^{(k+1)} := \beta/2$ for `spec`). Set $F_\mu(\hat\gamma) := 0$ if $\hat\gamma$ is not admissible.

For each root type, $w \in \mathbb{Z}$, and $k \ge 0$, define the single-loop integral (for `fwd`/`hol` at $j_0$, or `spec` for $r \to 0$)
$$\mathcal{I}_{w, k}(\mu) := \sum_{\substack{(j_0, \dots, j_k) \\ j_0 = j_{\mathrm{start}},\, j_k = j_{\mathrm{end}} \\ j_i \sim j_{i-1}}} \sum_{(s_0, \dots, s_k) \in \{\pm 1\}^{k+1}} \int_{(0, \infty)^k} \mathbf{1}_{\ell_k > 0}\, F_\mu(\hat\gamma)\, d\ell_0 \cdots d\ell_{k-1}, \tag{37}$$
where $\ell_k := s_k\bigl(w\beta - \sum_{i=0}^{k-1} s_i \ell_i\bigr)$ (for $k = 0$, the integral is a single evaluation at $\ell_0 = s_0 w \beta$, and for `fwd`/`hol` we restrict to $s_0 = s_k = +1$ resp. $-1$). Write $\mathcal{I}_{w,k}^{\mathrm{fwd}, j_0}$, $\mathcal{I}_{w,k}^{\mathrm{hol}, j_0}$, and $\mathcal{I}_{w,k}^{\mathrm{spec}, r}$ to distinguish the three cases.

**Lemma 3.3 (Loop-deletion bound).**
For all $L \ge 3$, $\Gamma \in \{P_L, C_L\}$, $g > 0$, $\mu \in (0, 1)$, and $\beta > 0$,
$$\frac{1}{Z_\Gamma(\beta, \mu)} \sum_{N=0}^\infty (N - L)_+ Z_{\Gamma, N}(\beta, \mu) \le \sum_{j_0 = 1}^L \sum_{w=1}^\infty \sum_{k=0}^\infty \mathcal{I}_{w, k}^{\mathrm{fwd}, j_0}(\mu), \tag{38}$$
$$\frac{1}{Z_\Gamma(\beta, \mu)} \sum_{N=0}^\infty (L - N)_+ Z_{\Gamma, N}(\beta, \mu) \le \sum_{j_0 = 1}^L \sum_{w=-\infty}^{-1} \sum_{k=0}^\infty \mathcal{I}_{w, k}^{\mathrm{hol}, j_0}(\mu), \tag{39}$$
and, for $\Gamma = C_L$ and $1 \le r \le L - 1$,
$$\frac{Z_{C_L}^{(r)}(\beta, \mu)}{Z_{C_L}(\beta, \mu)} \le \sum_{w \in \mathbb{Z}} \sum_{k = d_L(0, r)}^\infty \mathcal{I}_{w, k}^{\mathrm{spec}, r}(\mu). \tag{40}$$

*Proof.* Fix a valid $\omega$, a pairing $\sigma \in \Sigma(\omega)$, and a root $x_0$ of one of the three types, and let $\gamma = \gamma(x_0)$ have unlabeled trajectory $\hat\gamma$. At every non-hop time $\tau \in (0, \beta)$, $0 \le r_j^+(\tau) \le e_j(\tau)$ and $0 \le r_j^-(\tau) \le h_j(\tau)$, so $\hat\gamma$ is admissible. Define $\tilde n_j(\tau) := n_j(\tau) - r_j^+(\tau) + r_j^-(\tau)$ (and $\tilde n_j(0) := \tilde n_j(0^+)$). If $n_j(\tau) \ge 1$, then $r_j^-(\tau) = 0$ and $\tilde n_j(\tau) = 1 + e_j(\tau) - r_j^+(\tau) \ge 1$; if $n_j(\tau) = 0$, then $r_j^+(\tau) = 0$ and $\tilde n_j(\tau) = r_j^-(\tau) \in \{0, 1\}$. Thus $\tilde e_j(\tau) = e_j(\tau) - r_j^+(\tau)$ and $\tilde h_j(\tau) = h_j(\tau) - r_j^-(\tau)$ everywhere.

Let $\tilde\omega$ be obtained from $\omega$ by replacing $\mathbf{n}(0)$ with $\tilde{\mathbf{n}}(0)$ and deleting all hops of $\gamma$ (including $s_*$ in the `spec` case). At every hop $s \in \gamma$, $\tilde{\mathbf{n}}$ is continuous: at $u_s$, either $n_{u_s}(t_s^-) \ge 2$ (both $n_{u_s}$ and $r_{u_s}^+$ decrease by $1$) or $n_{u_s}(t_s^-) = 1$ ($n_{u_s}$ decreases by $1$ and $r_{u_s}^-$ jumps from $0$ to $1$); at $v_s$, either $n_{v_s}(t_s^-) \ge 1$ (both $n_{v_s}$ and $r_{v_s}^+$ increase by $1$) or $n_{v_s}(t_s^-) = 0$ ($n_{v_s}$ increases by $1$ and $r_{v_s}^-$ drops from $1$ to $0$). At every remaining hop $s \notin \gamma$, $r^\pm$ are continuous at $t_s$ (all hop times are distinct), so $\tilde{\mathbf{n}}$ jumps by $-e_{u_s} + e_{v_s}$, and $s$ keeps its exact departure and arrival type:
- if $n_{u_s}(t_s^-) \ge 2$, the `+` edge entering $s$ lies outside $\gamma$, so $\tilde e_{u_s}(t_s^-) \ge 1$, i.e., $\tilde n_{u_s}(t_s^-) \ge 2$;
- if $n_{u_s}(t_s^-) = 1$, then $r_{u_s}^\pm(t_s^-) = 0$, so $\tilde n_{u_s}(t_s^-) = 1$;
- if $n_{v_s}(t_s^-) \ge 1$, then $\tilde n_{v_s}(t_s^-) \ge 1$;
- if $n_{v_s}(t_s^-) = 0$, the `-` edge leaving $s$ lies outside $\gamma$, so $r_{v_s}^-(t_s^-) = 0$ and $\tilde n_{v_s}(t_s^-) = 0$.

Also $\tilde{\mathbf{n}}(\beta^-) = \tilde{\mathbf{n}}(0)$ because each forward (resp. holon) slot of $\gamma$ matches one edge at $\beta^-$ with one at $0^+$. Hence $\tilde\omega$ is a valid periodic worldline with no special hop. Deleting the vertices and edges of $\gamma$ from $\mathcal{G}(\omega, \sigma)$ and relabeling the remaining $\tilde e_j(0) = e_j(0) - r_j^+(0^+)$ forward slots at each site $j$ in strictly increasing order produces a valid pairing $\tilde\sigma \in \Sigma(\tilde\omega)$.

*Fiber size.* For a fixed triple $(\tilde\omega, \tilde\sigma, \hat\gamma)$, $\omega$ is uniquely determined: $\mathbf{n}(0) = \tilde{\mathbf{n}}(0) + \mathbf{r}^+(0^+) - \mathbf{r}^-(0^+)$ and the hop set of $\omega$ is the disjoint union of that of $\tilde\omega$ and the hops of $\hat\gamma$ (whose times $t^{(i)} = \tau_i \bmod \beta$ and directed edges are fixed by $\hat\gamma$, plus $s_*$ for `spec`). Moreover, $\hat\gamma$ fixes the exact ordered sequence of $r_j^+(0^+)$ distinct forward-slot crossings of $\gamma$ at each site $j$ in traversal order starting at $x_0$ (for `fwd`, the first crossing at $j_0$ is $x_0$ itself), and holon slots carry no index. To reconstruct $(\sigma, x_0)$ from $(\tilde\omega, \tilde\sigma, \hat\gamma)$, it suffices to specify, for each $j$, an injective assignment of labels in $\{1, \dots, e_j(0)\}$ to those $r_j^+(0^+)$ ordered crossings; the remaining $\tilde e_j(0)$ labels then go to $\tilde\sigma$'s forward slots in strictly increasing order. Therefore the fiber over $(\tilde\omega, \tilde\sigma, \hat\gamma)$ has cardinality at most (in fact equal to, whenever nonempty) $\prod_{j=1}^L \frac{e_j(0)!}{\tilde e_j(0)!}$.

*Weight ratio.* Combining Lemma 3.1 and (33), compare $\bigl(\prod_j \frac{e_j(0)!}{\tilde e_j(0)!}\bigr) W_\mu(\omega) p(\sigma \mid \omega)$ with $W_\mu(\tilde\omega) p(\tilde\sigma \mid \tilde\omega)$:
1. The slot factorials cancel identically to $1$.
2. Each remaining hop $s \notin \gamma$ contributes ratio $1$ if $\tilde n_{u_s}(t_s^-) = 1$, and $\frac{(m + r)/(m + r - 1)}{m/(m - 1)} \le 1$ if $\tilde n_{u_s}(t_s^-) = m \ge 2$ and $r = r_{u_s}^+(t_s^-) \ge 0$, since $x \mapsto \frac{x}{x - 1} = 1 + \frac{1}{x - 1}$ is decreasing on $(1, \infty)$.
3. The $k$ ordinary hops of $\gamma$ contribute $g^k$ (and $s_*$ contributes $1$). For each $i \in \mathcal{J}$, the hop $s$ terminating segment $i$ at time $t = t^{(i+1)}$ and departure site $u = j_i$ contributes $1 = \kappa_i(\hat\gamma)$ if $s_i = -1$ (since $n_u(t^-) = 1$), and $\frac{\tilde n + r}{\tilde n + r - 1} \le \frac{r + 1}{r} = \kappa_i(\hat\gamma)$ if $s_i = +1$ (since $\tilde n = \tilde n_u(t^-) \ge 1$ and $r = r_u^+(t^-) \ge 1$).
4. At each $(j, \tau)$, $V_\mu(n_j) - V_\mu(\tilde n_j)$ equals $0$ if $r_j^+ = r_j^- = 0$; equals $V_\mu(0) - V_\mu(1) = \mu$ if $r_j^- = 1$ (since $n_j = 0, \tilde n_j = 1$); and equals $V_\mu(\tilde n + r) - V_\mu(\tilde n) = r \tilde n + \frac{r(r-1)}{2} - \mu r \ge r(1 - \mu) + \frac{r(r-1)}{2}$ if $r_j^+ = r \ge 1$ (since $\tilde n = \tilde n_j \ge 1$).

Hence, whenever $(\omega, \sigma, x_0)$ maps to $(\tilde\omega, \tilde\sigma, \hat\gamma)$,
$$\left(\prod_{j=1}^L \frac{e_j(0)!}{\tilde e_j(0)!}\right) W_\mu(\omega)\, p(\sigma \mid \omega) \le W_\mu(\tilde\omega)\, p(\tilde\sigma \mid \tilde\omega)\, F_\mu(\hat\gamma). \tag{41}$$

*Integration and Jacobian.* In (32), rewrite $\int_{0 < t_1 < \dots < t_M < \beta}$ as $\frac{1}{M!} \int_{(0, \beta)^M}$ (discarding the Lebesgue-null set where two times coincide or equal $\beta/2$). For fixed $k \in \{0, \dots, M\}$ and $\tilde M = M - k$, summing over the ordered $k$-tuple of indices $(i_1, \dots, i_k)$ of the ordinary hops $(s^{(1)}, \dots, s^{(k)})$ of $\gamma$ yields $\frac{M!}{\tilde M!}$ identical integrals, leaving $\frac{1}{\tilde M!} \int_{(0, \beta)^{\tilde M}} d\tilde t \int_{(0, \beta)^k} dt^{(1)} \cdots dt^{(k)}$ (for $k = 0$, there is no $dt$ integral). For fixed $(s_0, \dots, s_k)$, $w \in \mathbb{Z}$, and pairwise distinct $(t^{(1)}, \dots, t^{(k)}) \in ((0, \beta) \setminus \{\tau_0\})^k$ (setting $t^{(0)} := \tau_0$), each possible duration $\ell_i > 0$ ($0 \le i \le k - 1$) satisfies $s_i \ell_i \equiv t^{(i+1)} - t^{(i)} \pmod \beta$, so it is uniquely indexed by $m_i := \lfloor \ell_i / \beta \rfloor \in \mathbb{Z}_{\ge 0}$, and $\ell_k = s_k(w\beta - \sum_{i=0}^{k-1} s_i \ell_i)$ is then uniquely fixed (with $\ell_k > 0$ and $t^{(k)} + s_k \ell_k \equiv \tau_0 \pmod \beta$). Conversely, the map $(\ell_0, \dots, \ell_{k-1}) \mapsto \bigl((t^{(1)}, \dots, t^{(k)}), (m_0, \dots, m_{k-1})\bigr)$ with $t^{(i)} = (\tau_0 + \sum_{q=0}^{i-1} s_q \ell_q) \bmod \beta$ is a bijection outside a Lebesgue-null set, and on each open cell where no $\tau_i \in \beta\mathbb{Z}$ and no $\ell_i \in \beta\mathbb{Z}$ its Jacobian matrix $\partial t^{(i)} / \partial \ell_q$ is lower triangular with diagonal entries $s_0, \dots, s_{k-1} \in \{\pm 1\}$, so $|\det| = 1$.

Applying (34) (for `fwd`), (35) (for `hol`), or the single root $x_0 = s_*$ (for `spec`), summing (41) over all fibers (dropping the compatibility constraint between $\tilde\omega$ and $\hat\gamma$ by nonnegativity), and using Tonelli's theorem factors out $\sum_{\tilde\omega, \tilde\sigma} W_\mu(\tilde\omega) p(\tilde\sigma \mid \tilde\omega) = Z_\Gamma(\beta, \mu)$. Dividing by $Z_\Gamma(\beta, \mu) > 0$ gives (38)–(40). $\square$

To bound $\mathcal{I}_{w, k}(\mu)$ uniformly in $w$ and $\beta$, define for $\mu \in (0, 1)$ the decay rates $\lambda_+(\mu) := 1 - \mu$, $\lambda_-(\mu) := \mu$, and $c_+ := 2$, $c_- := 1$. For $k \ge 1$, a walk $(j_0, \dots, j_{k-1})$ in $\Gamma$, signs $(s_0, \dots, s_{k-1}) \in \{\pm 1\}^k$, and $(\ell_0, \dots, \ell_{k-1}) \in (0, \infty)^k$, set $\tilde\tau_0 := 0$, $\tilde\tau_{i+1} := \tilde\tau_i + s_i \ell_i$, $\tilde I_i := (\min(\tilde\tau_i, \tilde\tau_{i+1}), \max(\tilde\tau_i, \tilde\tau_{i+1}))$, and define
$$\Phi_\mu\bigl((j_i, s_i, \ell_i)_{i=0}^{k-1}\bigr) := \mathbf{1}_{\mathrm{excl}} \left(\prod_{i=0}^{k-1} \tilde c_i\, e^{-\lambda_{s_i}(\mu) \ell_i}\right) \exp\!\left(-\sum_{\substack{0 \le p < q \le k-1 \\ j_p = j_q,\, s_p = s_q = +1}} |\tilde I_p \cap \tilde I_q|\right), \tag{42}$$
where $\mathbf{1}_{\mathrm{excl}} = 1$ if $\tilde I_p \cap \tilde I_q = \emptyset$ for all $0 \le p < q \le k - 1$ with $j_p = j_q$ and $(s_p, s_q) \ne (+1, +1)$ (and $0$ otherwise), $\tilde c_i := 1$ if $s_i = -1$, and $\tilde c_i := \frac{\tilde r_i + 1}{\tilde r_i}$ if $s_i = +1$, with
$$\tilde r_i := 1 + \#\bigl\{p \in \{0, \dots, k - 1\} \setminus \{i\} : j_p = j_i,\ s_p = +1,\ \tilde\tau_{i+1} \in \tilde I_p\bigr\}.$$
Put $B_0(\Gamma, j_0; \mu) := 1$ and, for $k \ge 1$,
$$B_k(\Gamma, j_0; \mu) := \sum_{\substack{(j_1, \dots, j_{k-1}) \\ j_i \sim j_{i-1}}} \sum_{(s_0, \dots, s_{k-1}) \in \{\pm 1\}^k} \int_{(0, \infty)^k} \Phi_\mu\bigl((j_i, s_i, \ell_i)_{i=0}^{k-1}\bigr)\, d\ell_0 \cdots d\ell_{k-1} \tag{43}$$
(for $k = 1$, the outer sum has a single empty tuple).

**Lemma 3.4 (Unwrapped reduction and two-point $\mu$-shift).**
*(a)* For every $\mu \in (0, 1)$, $w \in \mathbb{Z}$, and $k \ge 0$, $\mathcal{I}_{w, k}^{\mathrm{fwd}, j_0}(\mu) \le g^k B_k(\Gamma, j_0; \mu)$, $\mathcal{I}_{w, k}^{\mathrm{hol}, j_0}(\mu) \le g^k B_k(\Gamma, j_0; \mu)$, and (for $\Gamma = C_L$, $1 \le r \le L - 1$, $k \ge d_L(0, r)$) $\mathcal{I}_{w, k}^{\mathrm{spec}, r}(\mu) \le 2 g^k B_k(C_L, 0; \mu)$.

*(b)* Fix $g > 0$ and suppose $0 < \mu_1 < \mu_2 < 1$ are such that for each $\alpha \in \{1, 2\}$ there exist numbers $\bar B_k(\mu_\alpha) \ge 0$ with $B_k(\Gamma, j_0; \mu_\alpha) \le \bar B_k(\mu_\alpha)$ (for all $L \ge 3$, $\Gamma \in \{P_L, C_L\}$, $j_0 \in V(\Gamma)$, $k \ge 0$) and $K_\alpha := \sum_{k=0}^\infty g^k \bar B_k(\mu_\alpha) < \infty$. Then for every $L \ge 3$ and both $\Gamma = P_L$ and $\Gamma = C_L$,
$$E_{\Gamma, L+q}(g) - E_{\Gamma, L}(g) \ge \mu_2 q \quad (q \ge 1), \qquad E_{\Gamma, L-q}(g) - E_{\Gamma, L}(g) \ge -\mu_1 q \quad (1 \le q \le L),$$
so $\partial_\rho^+ e(1, g) \ge \mu_2$, $\partial_\rho^- e(1, g) \le \mu_1$, and $\Delta_c(g) \ge \mu_2 - \mu_1 > 0$. Moreover, for every $L \ge 3$, $1 \le r \le L - 1$, and every $\mu \in (0, 1)$,
$$G_L(r) \le \limsup_{\beta \to \infty} \sum_{k = d_L(0, r)}^\infty \mathcal{I}_{0, k}^{\mathrm{spec}, r}(\mu) \le 2 \sum_{k = d_L(0, r)}^\infty g^k B_k(C_L, 0; \mu). \tag{44}$$

*Proof.* (a) For $k = 0$, $F_\mu(\hat\gamma) \le 1 = B_0$. For $k \ge 1$ and any admissible $\hat\gamma$, note $I_i = \tilde I_i + \tau_0$. If $I_p \cap I_q \ne \emptyset$ for $j_p = j_q$ and $(s_p, s_q) \ne (+1, +1)$, reducing a non-hop point of $I_p \cap I_q$ modulo $\beta$ contradicts $r_{j_p}^- \le 1$ or $r_{j_p}^+ r_{j_p}^- = 0$; hence $\mathbf{1}_{\mathrm{excl}} = 1$. Writing $m_p(\tau) := \sum_{n \in \mathbb{Z}} \mathbf{1}_{I_p}(\tau + n\beta)$, we have $\int_0^\beta \sum_j r_j^\pm(\tau)\, d\tau = \sum_{i : s_i = \pm 1} \ell_i =: \ell_\pm(\hat\gamma)$, and for each site $j$,
$$\int_0^\beta \frac{r_j^+(\tau)(r_j^+(\tau) - 1)}{2}\, d\tau \ge \sum_{\substack{0 \le p < q \le k-1 \\ j_p = j_q = j,\, s_p = s_q = +1}} \int_0^\beta m_p(\tau) m_q(\tau)\, d\tau \ge \sum_{\substack{0 \le p < q \le k-1 \\ j_p = j_q = j,\, s_p = s_q = +1}} \int_0^\beta \sum_{n \in \mathbb{Z}} \mathbf{1}_{I_p \cap I_q}(\tau + n\beta)\, d\tau,$$
which equals $\sum |I_p \cap I_q| = \sum |\tilde I_p \cap \tilde I_q|$. For each $i \in \{0, \dots, k - 1\}$ with $s_i = +1$, if $p \ne i$ has $j_p = j_i$, $s_p = +1$, and $\tau_{i+1} \in I_p$, then since $I_p$ is open, $\tau_{i+1} - \eta \in I_p \cap I_i$ for all sufficiently small $\eta > 0$; thus $r_{j_i}^+(t^{(i+1)-}) \ge \tilde r_i$ and $\kappa_i(\hat\gamma) \le \tilde c_i$. Segment $k$ satisfies $e^{-\lambda_{s_k}(\mu) \ell_k} \le 1$ and (for `spec`) $\kappa_k(\hat\gamma) \le 2$. Finally, $j_k = j_{\mathrm{end}}$ is fixed (so we drop $\mathbf{1}_{j_{k-1} \sim j_{\mathrm{end}}} \le 1$), and $\sum_{s_k \in \{\pm 1\}} \mathbf{1}_{s_k(w\beta - \sum_{i=0}^{k-1} s_i \ell_i) > 0} \le 1$. This proves (a).

(b) In (36), $\ell_+(1 - \mu) + \ell_- \mu = \ell_+ - \mu(\ell_+ - \ell_-) = \ell_+ - \mu w \beta$ whenever $\sum_{i=0}^k s_i \ell_i = w\beta$. Therefore, for any $\mu, \mu' \in (0, 1)$,
$$F_\mu(\hat\gamma) = e^{(\mu - \mu') w \beta} F_{\mu'}(\hat\gamma), \qquad \text{so} \qquad \mathcal{I}_{w, k}(\mu) = e^{(\mu - \mu') w \beta} \mathcal{I}_{w, k}(\mu'). \tag{45}$$
In particular, $\mathcal{I}_{0, k}^{\mathrm{spec}, r}(\mu)$ is independent of $\mu \in (0, 1)$. Fix any $\mu \in (\mu_1, \mu_2)$. Applying (45) with $\mu' = \mu_2$ for $w \ge 1$ and $\mu' = \mu_1$ for $w \le -1$, together with Lemma 3.3 and part (a), gives
$$\frac{\sum_N (N - L)_+ Z_{\Gamma, N}(\beta, \mu)}{Z_\Gamma(\beta, \mu)} \le \frac{L K_2\, e^{-(\mu_2 - \mu)\beta}}{1 - e^{-(\mu_2 - \mu)\beta}}, \qquad \frac{\sum_N (L - N)_+ Z_{\Gamma, N}(\beta, \mu)}{Z_\Gamma(\beta, \mu)} \le \frac{L K_1\, e^{-(\mu - \mu_1)\beta}}{1 - e^{-(\mu - \mu_1)\beta}}.$$
Both right-hand sides vanish as $\beta \to \infty$. Since $\mathbf{1}_{N \ne L} \le (N - L)_+ + (L - N)_+$, we get $Z_{\Gamma, L}(\beta, \mu) / Z_\Gamma(\beta, \mu) \to 1$ as $\beta \to \infty$. For any $q \ge 1$,
$$\frac{e^{-\beta(E_{\Gamma, L+q} - E_{\Gamma, L} - \mu q)}}{\dim \mathcal{H}_{L,L}} \le \frac{Z_{\Gamma, L+q}(\beta, \mu)}{Z_{\Gamma, L}(\beta, \mu)} \le \frac{Z_\Gamma(\beta, \mu)}{Z_{\Gamma, L}(\beta, \mu)} \cdot \frac{L K_2\, e^{-(\mu_2 - \mu)\beta}}{1 - e^{-(\mu_2 - \mu)\beta}}.$$
Taking $-\frac{1}{\beta}\ln$ and sending $\beta \to \infty$ gives $E_{\Gamma, L+q} - E_{\Gamma, L} - \mu q \ge \mu_2 - \mu > 0$; sending $\mu \uparrow \mu_2$ yields $E_{\Gamma, L+q} - E_{\Gamma, L} \ge \mu_2 q$. Similarly, for $1 \le q \le L$, $E_{\Gamma, L-q} - E_{\Gamma, L} + \mu q \ge \mu - \mu_1 > 0$; sending $\mu \downarrow \mu_1$ yields $E_{\Gamma, L-q} - E_{\Gamma, L} \ge -\mu_1 q$. Taking $\Gamma = P_{kq'}$, $q = k p'$ ($p'/q' \in \mathbb{Q} \cap (0, 1)$), dividing by $k p'$, and sending $k \to \infty$ gives $\partial_\rho^+ e(1, g) \ge \mu_2$ and $\partial_\rho^- e(1, g) \le \mu_1$.

For (44), take $\mu_0 := \frac{1}{2}(\mu_1 + \mu_2) \in (\mu_1, \mu_2)$ and $\Gamma = C_L$. Since every $N$-sector trace in $Z_{C_L}^{(r)}(\beta, \mu_0)$ is nonnegative and $H_{C_L}(\mu_0) = H_L(g)$ on $\mathcal{H}_{L,L}$, (40), (45), and (a) give
$$\frac{\mathrm{Tr}_{\mathcal{H}_{L,L}}(e^{-\beta H_L(g)} b_0^\dagger b_r)}{Z_{C_L, L}(\beta, \mu_0)} \le \frac{Z_{C_L}(\beta, \mu_0)}{Z_{C_L, L}(\beta, \mu_0)} \left(\sum_{k = d_L(0, r)}^\infty \mathcal{I}_{0, k}^{\mathrm{spec}, r}(\mu) + \frac{2 K_2\, e^{-(\mu_2 - \mu_0)\beta}}{1 - e^{-(\mu_2 - \mu_0)\beta}} + \frac{2 K_1\, e^{-(\mu_0 - \mu_1)\beta}}{1 - e^{-(\mu_0 - \mu_1)\beta}}\right)$$
for any $\mu \in (0, 1)$. Because $\mathcal{H}_{L,L}$ is finite-dimensional and $E_{L,L}(g)$ is simple, the left-hand side converges to $G_L(r)$ as $\beta \to \infty$, while $Z_{C_L}/Z_{C_L, L} \to 1$ and the $w \ne 0$ sums vanish. Taking $\limsup_{\beta \to \infty}$ and applying (a) gives (44). $\square$

### 3.3. Proof of Theorem 1(a)

For $\mu \in (0, 1)$, define $f_\mu(x) := 2 e^{-(1-\mu)x} \mathbf{1}_{x > 0} + e^{\mu x} \mathbf{1}_{x < 0}$. Then $\|f_\mu\|_\infty = 2$ and $\|f_\mu\|_1 = \frac{2}{1-\mu} + \frac{1}{\mu} = \frac{1+\mu}{\mu(1-\mu)}$. By Cauchy–Schwarz, $\|f_\mu\|_1 = \|f_\mu\|_1\bigl((1 - \mu) + \mu\bigr) \ge (\sqrt{2} + 1)^2 = 3 + 2\sqrt{2}$, with equality at $\mu_* := \sqrt{2} - 1 \in (0, 1)$. Thus $\frac{1}{2\|f_{\mu_*}\|_1} = \frac{1}{6 + 4\sqrt{2}} = \frac{3 - 2\sqrt{2}}{2} = g_{\mathrm{MF}}$.

For $g \in (0, g_{\mathrm{MF}})$, the condition $2g \|f_\mu\|_1 < 1$ is equivalent to $Q(\mu) := \mu^2 - (1 - 2g)\mu + 2g < 0$. Its discriminant is $1 - 12g + 4g^2 > 0$, $Q(0) = 2g > 0$, $Q(1) = 4g > 0$, and $\frac{1 - 2g}{2} \in (0, 1/2)$, so its roots satisfy $0 < \mu_-^{\mathrm{MF}}(g) < \mu_* < \mu_+^{\mathrm{MF}}(g) < 1$ and $2g \|f_\mu\|_1 < 1$ for all $\mu \in (\mu_-^{\mathrm{MF}}(g), \mu_+^{\mathrm{MF}}(g))$. Dropping all exclusions and overlap penalties in (42) and using $\tilde c_i \le c_{s_i}$ and $\deg_\Gamma \le 2$ gives $B_k(\Gamma, j_0; \mu) \le (2 \|f_\mu\|_1)^k$ for all $k \ge 0$. Applying Lemma 3.4(b) to arbitrary $\mu_-^{\mathrm{MF}}(g) < \mu_1 < \mu_2 < \mu_+^{\mathrm{MF}}(g)$ and then letting $\mu_1 \downarrow \mu_-^{\mathrm{MF}}(g)$ and $\mu_2 \uparrow \mu_+^{\mathrm{MF}}(g)$ yields (6) and $\Delta_c(g) \ge \mu_+^{\mathrm{MF}}(g) - \mu_-^{\mathrm{MF}}(g) = \sqrt{1 - 12g + 4g^2}$.

For the correlation bound, fix $\mu = \mu_*$ (so $2g \|f_{\mu_*}\|_1 = g/g_{\mathrm{MF}} < 1$). In $\mathcal{I}_{0, k}^{\mathrm{spec}, r}(\mu)$ ($k \ge 1$), bounding $F_\mu(\hat\gamma) \le g^k \prod_{i=0}^k c_{s_i} e^{-\lambda_{s_i}(\mu) \ell_i}$ and setting $x_i := s_i \ell_i \in \mathbb{R} \setminus \{0\}$ gives
$$\mathcal{I}_{0, k}^{\mathrm{spec}, r}(\mu) \le g^k (A_{C_L}^k)_{0, r} \int_{\mathbb{R}^k} f_\mu(x_0) \cdots f_\mu(x_{k-1}) f_\mu\!\left(-\sum_{i=0}^{k-1} x_i\right) dx_0 \cdots dx_{k-1} = g^k (A_{C_L}^k)_{0, r}\, f_\mu^{*(k+1)}(0), \tag{46}$$
where $A_{C_L}$ is the adjacency matrix of $C_L$ and $f_\mu^{*(k+1)}$ is the $(k+1)$-fold convolution of $f_\mu$. Note that $f_\mu^{*(k+1)}$ is continuous for $k \ge 1$ (since $f_\mu \in L^1 \cap L^\infty$) and satisfies $f_\mu^{*(k+1)}(0) \le \|f_\mu\|_\infty \|f_\mu\|_1^k = 2 \|f_\mu\|_1^k$. Its Fourier transform is $\hat f_\mu(\omega)^{k+1}$, where
$$\hat f_\mu(\omega) = \int_{\mathbb{R}} f_\mu(x) e^{-i\omega x}\, dx = \frac{2}{1 - \mu + i\omega} + \frac{1}{\mu - i\omega} = h_\mu(-i\omega), \qquad h_\mu(z) := \frac{2}{1 - \mu - z} + \frac{1}{\mu + z}.$$
Since $|\hat f_\mu(\omega)| \le \|f_\mu\|_1$ and $|\hat f_\mu(\omega)| = O((1 + |\omega|)^{-1})$, we have $\hat f_\mu^{k+1} \in L^1(\mathbb{R})$ for all $k \ge 1$. For any real $J$ with $|J| \le 2g$, we have $|J \hat f_\mu(\omega)| \le g/g_{\mathrm{MF}} < 1$, so Fourier inversion, dominated convergence, and the substitution $z = i\omega$ (after $\omega \mapsto -\omega$) yield
$$\sum_{k=1}^\infty J^k f_\mu^{*(k+1)}(0) = \int_{-\infty}^\infty \frac{J \hat f_\mu(\omega)^2}{1 - J \hat f_\mu(\omega)}\, \frac{d\omega}{2\pi} = \frac{1}{2\pi i} \int_{-i\infty}^{i\infty} R_J(z)\, dz, \qquad R_J(z) := \frac{h_\mu(z)}{1 - J h_\mu(z)} - h_\mu(z).$$
Write $h_\mu(z) = \frac{-(z + 1 + \mu)}{z^2 - (1 - 2\mu)z - \mu(1 - \mu)}$, so $\frac{h_\mu(z)}{1 - J h_\mu(z)} = \frac{-(z + 1 + \mu)}{P_J(z)}$ with
$$P_J(z) := z^2 - (1 - 2\mu - J)z - \mu(1 - \mu) + J(1 + \mu).$$
Then $P_J(0) = -\mu(1 - \mu) + J(1 + \mu) \le -\mu(1 - \mu) + 2g(1 + \mu) < 0$, and the discriminant of $P_J$ is $(1 - 2\mu - J)^2 + 4\mu(1 - \mu) - 4J(1 + \mu) = 1 - 6J + J^2 > 0$. Thus $P_J(z) = (z - z_-)(z - z_+)$ with $z_- < 0 < z_+$ and $z_\pm = \frac{1}{2}(1 - 2\mu - J \pm \sqrt{1 - 6J + J^2})$. For $J \ne 0$, $P_J(-\mu) = J \ne 0$, so $z_- \ne -\mu$. Because $R_J(z) = O(|z|^{-2})$ as $|z| \to \infty$, closing the contour by a counterclockwise semicircle in $\mathrm{Re}\, z < 0$ encloses only the two simple poles $z = z_-$ and $z = -\mu$, giving
$$\sum_{k=1}^\infty J^k f_\mu^{*(k+1)}(0) = \frac{-(z_- + 1 + \mu)}{z_- - z_+} - 1 = \frac{z_- + 1 + \mu}{\sqrt{1 - 6J + J^2}} - 1 = \frac{3 - J}{2\sqrt{1 - 6J + J^2}} - \frac{3}{2}, \tag{47}$$
which also holds at $J = 0$ (both sides vanish).

Substituting $(A_{C_L}^k)_{0, r} = \frac{1}{L}\sum_{m=0}^{L-1} (2\cos q_m)^k \cos(q_m r)$ into (44) and (46), summing over $k \ge 1$ with $J = 2g\cos q_m$, and using $\frac{1}{L}\sum_{m=0}^{L-1} \cos(q_m r) = 0$ for $1 \le r \le L - 1$ gives (7). Letting $L \to \infty$ (the integrand is continuous on $[-\pi, \pi]$) gives the first inequality in (8). For the second, expand the integrand back via (47) at $\mu = \mu_*$ (uniformly convergent in $q$): for $r \ge 1$, $\int_{-\pi}^\pi \frac{dq}{2\pi} (2\cos q)^k \cos(qr) = (A_{\mathbb{Z}}^k)_{0, r} \ge 0$ and $f_{\mu_*}^{*(k+1)}(0) \le 2 \|f_{\mu_*}\|_1^k = 2(2 g_{\mathrm{MF}})^{-k}$, so with $\alpha := g_{\mathrm{MF}}/g > 1$ (and adding the vanishing $k = 0$ term),
$$\int_{-\pi}^{\pi} \frac{dq}{2\pi} \frac{3 - 2g\cos q}{2\sqrt{1 - 12g\cos q + 4g^2\cos^2 q}} \cos(qr) \le 2 \sum_{k=0}^\infty \alpha^{-k} \int_{-\pi}^{\pi} \frac{dq}{2\pi} (\cos q)^k \cos(qr) = 2\alpha \int_{-\pi}^{\pi} \frac{\cos(qr)}{\alpha - \cos q}\, \frac{dq}{2\pi}.$$
Put $\zeta := \alpha - \sqrt{\alpha^2 - 1} = e^{-\operatorname{arccosh}\alpha} \in (0, 1)$. Then $\alpha = \frac{\zeta + \zeta^{-1}}{2}$ and $\sqrt{\alpha^2 - 1} = \frac{1 - \zeta^2}{2\zeta}$, so $\frac{\sqrt{\alpha^2 - 1}}{\alpha - \cos q} = \frac{1 - \zeta^2}{1 - 2\zeta\cos q + \zeta^2} = 1 + 2\sum_{n=1}^\infty \zeta^n \cos(nq)$ uniformly on $[-\pi, \pi]$. Integrating against $\cos(qr)\frac{dq}{2\pi}$ gives $\frac{2\alpha}{\sqrt{\alpha^2 - 1}} \zeta^r = \frac{2}{\sqrt{1 - (g/g_{\mathrm{MF}})^2}} e^{-r \operatorname{arccosh}(g_{\mathrm{MF}}/g)}$, proving (8). $\square$

### 3.4. Backtracking-triple geometry and proof of Theorem 1(b)

Consider any three consecutive segments $(i - 2, i - 1, i)$ ($2 \le i \le k - 1$) with $j_{i-2} = j_i$ (a backtrack), signs $(\sigma_0, \sigma_1, \sigma_2) = (s_{i-2}, s_{i-1}, s_i)$, and durations $(x_0, x_1, x_2) = (\ell_{i-2}, \ell_{i-1}, \ell_i) \in (0, \infty)^3$. Shifting time so that $\tilde\tau_{i-1} = 0$, the intervals $J_0 = \tilde I_{i-2} - \tilde\tau_{i-1}$ and $J_2 = \tilde I_i - \tilde\tau_{i-1}$ at the same site $j_i$ fall into eight cases:
- $(+, +, +)$: $J_0 = (-x_0, 0)$, $J_2 = (x_1, x_1 + x_2)$, disjoint.
- $(+, +, -)$: $J_0 = (-x_0, 0)$, $J_2 = (x_1 - x_2, x_1)$; disjoint iff $x_2 \le x_1$.
- $(+, -, -)$: $J_0 = (-x_0, 0)$, $J_2 = (-x_1 - x_2, -x_1)$; disjoint iff $x_1 \ge x_0$.
- $(-, +, +)$: $J_0 = (0, x_0)$, $J_2 = (x_1, x_1 + x_2)$; disjoint iff $x_1 \ge x_0$.
- $(-, +, -)$: $J_0 = (0, x_0)$, $J_2 = (x_1 - x_2, x_1)$; disjoint iff $x_1 \ge x_0 + x_2$.
- $(-, -, +)$: $J_0 = (0, x_0)$, $J_2 = (-x_1, -x_1 + x_2)$; disjoint iff $x_2 \le x_1$.
- $(-, -, -)$: $J_0 = (0, x_0)$, $J_2 = (-x_1 - x_2, -x_1)$, disjoint.
- $(+, -, +)$: $J_0 = (-x_0, 0)$, $J_2 = (-x_1, -x_1 + x_2)$. Their overlap length is
  $$|J_0 \cap J_2| = \max\bigl(0, \min(0, x_2 - x_1) - \max(-x_0, -x_1)\bigr) = \max\bigl(0, \min(x_0, x_1, x_2, x_0 + x_2 - x_1)\bigr). \tag{48}$$
  Moreover, the right endpoint $x_2 - x_1$ of $J_2$ lies in $J_0$ (i.e., $\tilde\tau_{i+1} \in \tilde I_{i-2}$) iff $x_2 < x_1 < x_0 + x_2$; and the right endpoint $0$ of $J_0$ lies in $J_2$ (i.e., $\tilde\tau_{i-1} \in \tilde I_i$) iff $x_2 > x_1$.

*Proof of Theorem 1(b).* Fix $\mu \in (0, 1)$ and put $a = 1 - \mu$, $b = \mu$, so $a + b = 1$. For $k \ge 1$, write $k = 3q + r_0$ with $q \in \mathbb{Z}_{\ge 0}$ and $r_0 \in \{0, 1, 2\}$. In (42), retain only the exclusions, overlap penalties, and $\tilde r_i$ increments coming from the *disjoint* triples $(3t, 3t + 1, 3t + 2)$ for $0 \le t \le q - 1$ (since they are disjoint, no segment belongs to two triples, so in a backtracking $(+, -, +)$ triple whenever $x_1 < x_0 + x_2$ and $x_2 \ne x_1$, either $\tilde r_{3t+2} \ge 2$ or $\tilde r_{3t} \ge 2$, giving $\tilde c_{3t} \tilde c_{3t+1} \tilde c_{3t+2} \le 2 \cdot 1 \cdot \frac{3}{2} = 4 \cdot \frac{3}{4}$).

For a non-backtracking triple ($j_{3t+2} \ne j_{3t}$), summing over signs and integrating over $(0, \infty)^3$ gives $(\frac{2}{a} + \frac{1}{b})^3$. For a backtracking triple ($j_{3t+2} = j_{3t}$), using $a + b = 1$:
- $(+, +, +)$ gives $8/a^3$; $(-,-,-)$ gives $1/b^3$;
- $(+, +, -)$ and $(-, +, +)$ each have $c_{\sigma_0} c_{\sigma_1} c_{\sigma_2} = 4$ and integral $\int_0^\infty e^{-a x_0}\, dx_0 \int_0^\infty e^{-a x_1} \int_0^{x_1} e^{-b x_2}\, dx_2\, dx_1 = \frac{1}{a^2(a+b)} = \frac{1}{a^2}$, contributing $8/a^2$ together;
- $(+, -, -)$ and $(-, -, +)$ each have $c_{\sigma_0} c_{\sigma_1} c_{\sigma_2} = 2$ and integral $\frac{1}{b^2(a+b)} = \frac{1}{b^2}$, contributing $4/b^2$ together;
- $(-, +, -)$ has $c_{\sigma_0} c_{\sigma_1} c_{\sigma_2} = 2$ and integral $\int_{(0,\infty)^3} e^{-b x_0 - a(x_0 + x_2 + u) - b x_2}\, dx_0\, dx_2\, du = \frac{1}{a(a+b)^2} = \frac{1}{a}$ (setting $u = x_1 - x_0 - x_2 > 0$), contributing $2/a$;
- $(+, -, +)$ has $c_{\sigma_0} c_{\sigma_1} c_{\sigma_2} = 4$. Up to a Lebesgue-null set, $(0, \infty)^3$ splits into the disjoint region $x_1 > x_0 + x_2$ (integral $\frac{1}{b(a+b)^2} = \frac{1}{b}$ by setting $u = x_1 - x_0 - x_2$) and four overlapping subregions with $x_1 < x_0 + x_2$ and $x_2 \ne x_1$, each carrying factor $\frac{3}{4} e^{-|J_0 \cap J_2|}$:
  1. $0 < x_2 < x_1 < x_0$ ($|J_0 \cap J_2| = x_2$): with $u = x_2$, $v = x_1 - x_2$, $w = x_0 - x_1 > 0$, the exponent is $(2a + b + 1)u + (a + b)v + aw = (2 + a)u + v + aw$, giving $\frac{1}{a(2+a)}$;
  2. $0 < x_1 < x_0$ and $x_2 > x_1$ ($|J_0 \cap J_2| = x_1$): with $u = x_1$, $v = x_0 - x_1$, $w = x_2 - x_1 > 0$, the exponent is $(2 + a)u + av + aw$, giving $\frac{1}{a^2(2+a)}$;
  3. $x_1 > x_0$ and $0 < x_2 - (x_1 - x_0) < x_0$ ($|J_0 \cap J_2| = x_2 - x_1 + x_0$): with $u = x_1 - x_0$, $v = x_2 - u$, $w = x_0 - v > 0$, the exponent is $u + (2 + a)v + w$, giving $\frac{1}{2+a}$;
  4. $x_1 > x_0$ and $x_2 > x_1$ ($|J_0 \cap J_2| = x_0$): with $u = x_1 - x_0$, $v = x_0$, $w = x_2 - x_1 > 0$, the exponent is $u + (2 + a)v + aw$, giving $\frac{1}{a(2+a)}$.

  These four sum to $\frac{1}{2+a}(\frac{1}{a^2} + \frac{2}{a} + 1) = \frac{(1+a)^2}{a^2(2+a)}$, so $(+, -, +)$ contributes $\frac{4}{b} + \frac{3(1+a)^2}{a^2(2+a)}$.

Because $\Gamma$ is simple with maximum degree $2$, given $j_{3t}$ and $j_{3t+1} \sim j_{3t}$, there is $1$ neighbor $j_{3t+2} = j_{3t}$ and at most $1$ neighbor $j_{3t+2} \ne j_{3t}$. For $t = 0$ there are at most $2$ choices of $j_1$ (since $j_0$ is fixed), and for $1 \le t \le q - 1$ there are at most $2 \cdot 2 = 4$ choices of $(j_{3t}, j_{3t+1})$ given $j_{3t-1}$. Each of the $r_0$ remaining segments has at most $2$ site choices and integral $\|f_\mu\|_1$. Hence, for all $k = 3q + r_0 \ge 0$,
$$B_k(\Gamma, j_0; \mu) \le (2 \|f_\mu\|_1)^{r_0}\, S(\mu)^q. \tag{49}$$
At $\mu = 2/5$ ($a = 3/5$, $b = 2/5$), direct rational arithmetic gives
$$S(2/5) = 4\left[\frac{42875}{216} + \frac{1000}{27} + \frac{200}{9} + 25 + \frac{125}{8} + \frac{10}{3} + 10 + \frac{320}{39}\right] = \frac{33665}{27} + \frac{1280}{39} = \frac{449165}{351}.$$
Note $921^3 \cdot 449165 = 350{,}901{,}155{,}432{,}565 < 351 \cdot 10^{12}$, so $(351/449165)^{1/3} > 0.0921$. For any $g \in \bigl(0, (351/449165)^{1/3}\bigr)$, continuity of $S$ on $(0, 1)$ gives $\mu_1 < 2/5 < \mu_2$ in $(0, 1)$ with $g^3 S(\mu_\alpha) < 1$ ($\alpha = 1, 2$). By (49) and Lemma 3.4(b) (taking $\mu = 2/5$ in (44)), $\Delta_c(g) \ge \mu_2 - \mu_1 > 0$ and, since $S(2/5)^q = S(2/5)^{k/3} S(2/5)^{-r_0/3}$, $G_g^+(r) \le C(g)\bigl(S(2/5)^{1/3} g\bigr)^r$ for all $r \ge 1$. Finally, at $\mu_1 = 39/100$ and $\mu_2 = 21/50$, exact rational evaluation (also checked in `verify.py`) gives
$$S(39/100) = \frac{501{,}209{,}181{,}108{,}400}{390{,}464{,}292{,}231} < 1284, \qquad S(21/50) = \frac{12{,}456{,}330{,}968{,}600}{9{,}712{,}260{,}747} < 1283,$$
while $(1/0.092)^3 = (250/23)^3 = \frac{15{,}625{,}000}{12{,}167} > 1284$. Thus $g^3 S(\mu_\alpha) < 1$ for all $g \in (0, 0.092]$, so Lemma 3.4(b) yields $\Delta_c(g) \ge \frac{21}{50} - \frac{39}{100} = 0.03$. $\square$

### 3.5. Proof of Theorem 1(c) (computer-assisted)

Now retain *all* overlapping consecutive triples $(i - 2, i - 1, i)$ for $2 \le i \le k - 1$ ($k \ge 2$). The unordered pairs $\{i - 2, i\}$ ($2 \le i \le k - 1$) are pairwise distinct, so the overlap penalties $\exp(-|\tilde I_{i-2} \cap \tilde I_i|)$ multiply without double counting. For each $i \in \{0, \dots, k - 1\}$ with $s_i = +1$, define two indicators $A_i, B_i \in \{0, 1\}$:
- $A_i := 1$ if $i \ge 2$, $j_{i-2} = j_i$, $(s_{i-2}, s_{i-1}, s_i) = (+, -, +)$, and $\ell_i < \ell_{i-1} < \ell_{i-2} + \ell_i$ (so $\tilde\tau_{i+1} \in \tilde I_{i-2}$); else $A_i := 0$.
- $B_i := 1$ if $i \le k - 3$, $j_i = j_{i+2}$, $(s_i, s_{i+1}, s_{i+2}) = (+, -, +)$, and $\ell_{i+2} > \ell_{i+1}$ (so $\tilde\tau_{i+1} \in \tilde I_{i+2}$); else $B_i := 0$.

Since $i - 2$, $i$, and $i + 2$ are distinct indices, $\tilde r_i \ge 1 + A_i + B_i$. Because $r \mapsto \frac{r+1}{2r}$ is decreasing and $\frac{2}{2} = 1$, $\frac{3}{4} = \frac{3}{4} < \frac{8}{9}$, and $\frac{4}{6} = \frac{2}{3} = \frac{3}{4} \cdot \frac{8}{9}$, we have
$$\frac{\tilde c_i}{2} = \frac{\tilde r_i + 1}{2 \tilde r_i} \le \left(\frac{3}{4}\right)^{A_i} \left(\frac{8}{9}\right)^{B_i}$$
for all $(A_i, B_i) \in \{0, 1\}^2$. Re-indexing $\prod_{i=0}^{k-1} (3/4)^{A_i} (8/9)^{B_i} = \prod_{i=2}^{k-1} (3/4)^{A_i} (8/9)^{B_{i-2}}$ (setting $A_i = B_i = 0$ when $s_i = -1$), we obtain for every $k \ge 2$,
$$\Phi_\mu\bigl((j_i, s_i, \ell_i)_{i=0}^{k-1}\bigr) \le \left(\prod_{i=0}^{k-1} c_{s_i} e^{-\lambda_{s_i}(\mu) \ell_i}\right) \prod_{i=2}^{k-1} \psi(j_{i-2}, j_i; s_{i-2}, s_{i-1}, s_i; \ell_{i-2}, \ell_{i-1}, \ell_i),$$
where $\psi = 1$ if $j_{i-2} \ne j_i$, and for $j_{i-2} = j_i$, $\psi$ equals the backtracking factor $\beta_{\mathrm{bt}}(\sigma_0, \sigma_1, \sigma_2; x_0, x_1, x_2)$: $1$ for $(+,+,+)$ and $(-,-,-)$; $\mathbf{1}_{x_2 \le x_1}$ for $(+,+,-)$ and $(-,-,+)$; $\mathbf{1}_{x_1 \ge x_0}$ for $(+,-,-)$ and $(-,+,+)$; $\mathbf{1}_{x_1 \ge x_0 + x_2}$ for $(-,+,-)$; and for $(+,-,+)$,
$$\beta_{\mathrm{bt}}(+, -, +; x_0, x_1, x_2) = e^{-|J_0 \cap J_2|} \cdot \begin{cases} 3/4 & \text{if } x_2 < x_1 < x_0 + x_2, \\ 8/9 & \text{if } x_2 > x_1, \\ 1 & \text{otherwise.} \end{cases}$$

Fix any integer $K \ge 1$ and any strictly increasing sequence $0 = e_0 < e_1 < \dots < e_{K-1} < e_K := \infty$. The open bins $D_a := (e_a, e_{a+1})$ ($0 \le a \le K - 1$) partition $(0, \infty)$ up to a finite (Lebesgue-null) set. For $(x_0, x_1, x_2) \in D_{a_0} \times D_{a_1} \times D_{a_2}$, define an upper bound $\bar F(\sigma_0, \sigma_1, \sigma_2; a_0, a_1, a_2) \ge 1 + \beta_{\mathrm{bt}}(\sigma_0, \sigma_1, \sigma_2; x_0, x_1, x_2)$ as follows: set $\bar F := 2$ whenever $a_1 = K - 1$ or $(\sigma_0, \sigma_1, \sigma_2) \in \{(+,+,+), (-,-,-)\}$; for $a_1 < K - 1$, write $l_q = e_{a_q}$ and $h_q = e_{a_q + 1}$, and set:
- for $(+,+,-)$ and $(-,-,+)$: $\bar F := 1$ if $l_2 \ge h_1$ (then $x_2 > l_2 \ge h_1 > x_1$), else $2$;
- for $(+,-,-)$ and $(-,+,+)$: $\bar F := 1$ if $h_1 \le l_0$ (then $x_1 < h_1 \le l_0 < x_0$), else $2$;
- for $(-,+,-)$: $\bar F := 1$ if $h_1 \le l_0 + l_2$ (then $x_1 < h_1 \le l_0 + l_2 < x_0 + x_2$), else $2$;
- for $(+,-,+)$: put $d := \max(0, \min(l_0, l_1, l_2, l_0 + l_2 - h_1)) \le |J_0 \cap J_2|$ (by (48)), and set $\bar F := 1 + \frac{3}{4} e^{-d}$ if $a_2 < K - 1$, $h_2 \le l_1$, and $h_1 \le l_0 + l_2$ (then $x_2 < h_2 \le l_1 < x_1 < h_1 \le l_0 + l_2 < x_0 + x_2$); else $\bar F := 1 + \frac{8}{9} e^{-d}$ if $l_2 \ge h_1$ (then $x_2 > l_2 \ge h_1 > x_1$); else $\bar F := 1 + e^{-d}$.

Set $w_\mu(\sigma, a) := c_\sigma \int_{D_a} e^{-\lambda_\sigma(\mu) x}\, dx = \frac{c_\sigma}{\lambda_\sigma(\mu)}\bigl(e^{-\lambda_\sigma(\mu) e_a} - e^{-\lambda_\sigma(\mu) e_{a+1}}\bigr)$ (with $e^{-\infty} := 0$). On the finite state space $\mathcal{X} := (\{+1, -1\} \times \{0, \dots, K - 1\})^2$, define the nonnegative linear operator $M_{K, \mu}$ by
$$(M_{K, \mu} v)(\sigma_0, a_0, \sigma_1, a_1) := \sum_{\sigma_2 \in \{\pm 1\}} \sum_{a_2 = 0}^{K-1} \bar F(\sigma_0, \sigma_1, \sigma_2; a_0, a_1, a_2)\, w_\mu(\sigma_2, a_2)\, v(\sigma_1, a_1, \sigma_2, a_2).$$
In (43), for $k \ge 2$, summing over $j_{k-1}, j_{k-2}, \dots, j_2$ in reverse order (each $j_i \sim j_{i-1}$ has $1$ choice $j_i = j_{i-2}$ and at most $1$ choice $j_i \ne j_{i-2}$) and then over $j_1 \sim j_0$ (at most $2$ choices), and partitioning $(0, \infty)^k$ into $\prod_{i=0}^{k-1} D_{a_i}$, yields
$$B_k(\Gamma, j_0; \mu) \le 2 \sum_{(\sigma_0, a_0, \sigma_1, a_1) \in \mathcal{X}} w_\mu(\sigma_0, a_0)\, w_\mu(\sigma_1, a_1)\, (M_{K, \mu}^{k-2} \mathbf{1})(\sigma_0, a_0, \sigma_1, a_1).$$
If there exist a strictly positive vector $v : \mathcal{X} \to \mathbb{Z}_{\ge 1}$ and a rational $\Lambda > 0$ such that $(M_{K, \mu} v)(x) \le \Lambda v(x)$ for all $x \in \mathcal{X}$ (Collatz–Wielandt), then since $\mathbf{1} \le v / v_{\min}$ and $M_{K, \mu}$ is entrywise nonnegative, induction gives $M_{K, \mu}^{k-2} \mathbf{1} \le \Lambda^{k-2} (v_{\max}/v_{\min}) \mathbf{1}$, and therefore
$$B_k(\Gamma, j_0; \mu) \le 2 \frac{v_{\max}}{v_{\min}} \|f_\mu\|_1^2\, \Lambda^{k-2} \qquad (k \ge 2), \tag{50}$$
while $B_0 = 1$ and $B_1 = \|f_\mu\|_1$.

In `verify.py` (`certify_cw_point`, encoding $+1$ as `0` and $-1$ as `1`), we take $K = 48$ ($|\mathcal{X}| = 9216$) and strictly increasing rational edges $e_a = \hat e_a / 10^4$ ($0 = \hat e_0 < \hat e_1 < \dots < \hat e_{47}$, generated near $-2\ln(1 - a/48)$ and checked for strict monotonicity). For every rational $x = p/q > 0$, `exp_neg_bounds` chooses $m \ge 0$ with $y = x / 2^m \in (0, 1]$, applies the positive-term Taylor enclosure
$$\sum_{n=0}^{26} \frac{y^n}{n!} \le e^y \le \sum_{n=0}^{26} \frac{y^n}{n!} + \frac{2 y^{27}}{27!}$$
(valid since $\sum_{n=27}^\infty \frac{y^n}{n!} \le \frac{y^{27}}{27!} \sum_{j=0}^\infty 2^{-j} = \frac{2 y^{27}}{27!}$ for $0 \le y \le 1$) in $40$-digit decimal arithmetic with directed rounding (`ROUND_FLOOR` for the lower bound, `ROUND_CEILING` for the upper bound), performs $m$ directed-rounded squarings, and takes directed-rounded reciprocals to enclose $e^{-x} \in [\mathrm{lo}, \mathrm{hi}]$. With scale $S_0 = 10^{12}$, it computes integer upper bounds $\hat w \ge S_0 w_\mu$ and $\hat F \ge S_0 \bar F$ (using exact integer ceilings for $\frac{3}{4}$ and $\frac{8}{9}$), obtains a candidate strictly positive integer vector $v : \mathcal{X} \to \{1, \dots, 10^{10}\}$ (floating-point power iteration is used solely to propose $v$), and checks in exact arbitrary-precision Python integer arithmetic that
$$\Lambda_{\mathrm{den}} \sum_{\sigma_2, a_2} \hat F(\sigma_0, \sigma_1, \sigma_2; a_0, a_1, a_2)\, \hat w(\sigma_2, a_2)\, v(\sigma_1, a_1, \sigma_2, a_2) \le \Lambda_{\mathrm{num}}\, S_0^2\, v(\sigma_0, a_0, \sigma_1, a_1)$$
for all $9216$ states, establishing $(M_{48, \mu} v) \le (\Lambda_{\mathrm{num}}/\Lambda_{\mathrm{den}}) v$ at four points:
- $\mu = 37/100$: $\max_x (M v)_x / v_x \le 9.386034 \le 9387/1000$;
- $\mu = 39/100$: $\max_x (M v)_x / v_x \le 9.379497 \le 9387/1000$;
- $\mu = 30/100$: $\max_x (M v)_x / v_x \le 9.850303 \le 986/100$;
- $\mu = 47/100$: $\max_x (M v)_x / v_x \le 9.779630 \le 986/100$.

Applying (50) and Lemma 3.4(b) to $(\mu_1, \mu_2) = (37/100, 39/100)$ gives $\Delta_c(g) \ge 0.02$ and (taking $\mu = 37/100$ in (44), with $d_L(0, r) = r$ for $L > 2r$) $G_g^+(r) \le C(g)(9.387\, g)^r$ for all $g \in (0, 1000/9387)$ and $r \ge 1$. Since $\frac{213}{2000} = 0.1065 < \frac{1000}{9387}$, this yields (10). Applying Lemma 3.4(b) to $(\mu_1, \mu_2) = (30/100, 47/100)$ gives $\Delta_c(g) \ge 0.17$ for all $g \in (0, 100/986)$ (and $0.10 < 100/986$). $\square$

### 3.6. Proof of Theorem 1(d)

Since $4\sqrt{2} = \sqrt{32} < 6$, we have $2 \|f_{\mu_*}\|_1 = 1/g_{\mathrm{MF}} = 6 + 4\sqrt{2} < 12$, so $g_{\mathrm{MF}} > 1/12 > 1/24$. Also,
$$f_{\mu_*}^{*2}(0) = \int_0^\infty 2 e^{-(1-\mu_*)x} e^{-\mu_* x}\, dx + \int_{-\infty}^0 e^{\mu_* x} \cdot 2 e^{(1-\mu_*)x}\, dx = 4.$$
For every $L \ge 4$ and $s \in (0, 1/24]$ (so $12s \le 1/2$), we have $(A_{C_L})_{0, 1} = 1$, $(A_{C_L}^2)_{0, 1} = 0$ (no triangles in $C_L$), and $(A_{C_L}^k)_{0, 1} \le 2^k$. By (44) and (46) at $\mu = \mu_*$, using $f_{\mu_*}^{*(k+1)}(0) \le 2 \|f_{\mu_*}\|_1^k$,
$$G_L(1; s) \le 4s + \sum_{k=3}^\infty 2 (12s)^k = 4s + \frac{2 (12s)^3}{1 - 12s} \le 4s + 4 \cdot 12^3 s^3 = 4s + 6912 s^3. \tag{51}$$
Similarly, since $\sum_{r=1}^{L-1} (A_{C_L}^k)_{0, r} \le 2^k$, we have $M_L(s) - 1 \le \sum_{k=1}^\infty 2(12s)^k = \frac{24s}{1 - 12s} \le 48s$. Integrating (25) from $0$ to $g \in (0, 1/24]$ (with $E_{L,L}(0) = 0$) gives, for all $L \ge 4$,
$$\frac{E_{L,L}(g)}{L} = -2 \int_0^g G_L(1; s)\, ds \ge -\int_0^g (8s + 13824 s^3)\, ds = -4g^2 - 3456 g^4. \tag{52}$$
Sending $L \to \infty$ gives the lower bound in (11).

*Depth-2 unitary trial state.* Let $L = 2M \ge 6$ be even, fix $s \in [0, 1]$, and put $c := \sqrt{1 - s^2}$. On two sites, set $|\pm\rangle := \frac{1}{\sqrt{2}}(|2, 0\rangle \pm |0, 2\rangle)$ and $|\phi\rangle := c |1, 1\rangle + s |+\rangle$. The single-site reduced density matrix of $|\phi\rangle$ is $\rho_1 = c^2 |1\rangle\langle 1| + \frac{s^2}{2}(|0\rangle\langle 0| + |2\rangle\langle 2|)$. Define a swap-symmetric, number-conserving two-site unitary $U$ by $U|1, 1\rangle = c|1, 1\rangle + s|+\rangle$, $U|+\rangle = -s|1, 1\rangle + c|+\rangle$, and $U = I$ on the orthogonal complement of $\mathrm{span}\{|1, 1\rangle, |+\rangle\}$ (in particular $U|-\rangle = |-\rangle$, so $\langle 2, 0 | U | 2, 0 \rangle = \langle 0, 2 | U | 0, 2 \rangle = \frac{c + 1}{2}$). Set
$$|\Psi_0\rangle := \bigotimes_{m=1}^M |\phi\rangle_{2m-1, 2m}, \qquad |\Psi_{\mathrm{tr}}\rangle := \left(\bigotimes_{m=1}^M U_{2m, 2m+1}\right) |\Psi_0\rangle \in \mathcal{H}_{L,L}$$
(with site $2M + 1 \equiv 1$). By $2$-site shift invariance, $\frac{1}{L}\langle \Psi_{\mathrm{tr}}, H_L(g) \Psi_{\mathrm{tr}} \rangle = e_V - \frac{g}{2}(e_{T,\mathrm{even}} + e_{T,\mathrm{odd}})$, where $e_V = \frac{1}{2}\langle V_{2,3} \rangle$, $e_{T,\mathrm{even}} = \langle T_{2,3} \rangle$, $e_{T,\mathrm{odd}} = \langle T_{3,4} \rangle$, with $V_{i,j} = \frac{1}{2}(n_i(n_i-1) + n_j(n_j-1))$ and $T_{i,j} = b_i^\dagger b_j + b_j^\dagger b_i$.

Since $L \ge 6$, the dimers $(1, 2)$, $(3, 4)$, and $(5, 6)$ are pairwise disjoint. On $(2, 3)$, the reduced state of $|\Psi_0\rangle$ is $\rho_1 \otimes \rho_1$, which is diagonal in the Fock basis and gives weight $c^4$ to $|1, 1\rangle$ and $\frac{s^4}{4}$ each to $|+\rangle$ and $|-\rangle$ (since $|2,0\rangle\langle 2,0| + |0,2\rangle\langle 0,2| = |+\rangle\langle +| + |-\rangle\langle -|$). Because $V_{2,3}|1,1\rangle = 0$, $V_{2,3}|+\rangle = |+\rangle$, and $\mathrm{Tr}((\rho_1 \otimes \rho_1) V_{2,3}) = s^2$,
$$e_V = \frac{1}{2}\left[s^2 + c^4 s^2 + \frac{s^4}{4}(c^2 - 1)\right] = \frac{1}{2}\left[s^2 + s^2\left((1 - s^2)^2 - \frac{s^4}{4}\right)\right] = s^2 - s^4 + \frac{3}{8} s^6 \le s^2.$$
For $T_{2,3}$, we have $T_{2,3}|1,1\rangle = 2|+\rangle$, $T_{2,3}|+\rangle = 2|1,1\rangle$, $\langle - | T_{2,3} | - \rangle = 0$, and $\langle x, y | T_{2,3} | x, y \rangle = 0$ on all Fock states, so
$$e_{T,\mathrm{even}} = c^4 (4cs) + \frac{s^4}{4}(-4cs) = 4 c^5 s - c s^5.$$
On $(3, 4)$, only $U_{2,3}$ and $U_{4,5}$ act, and the reduced state of $|\Psi_0\rangle$ on $(2, 3, 4, 5)$ is $\rho_1^{(2)} \otimes |\phi\rangle\langle\phi|_{3,4} \otimes \rho_1^{(5)}$. Putting $\tilde b := \mathrm{Tr}_2\bigl[(\rho_1^{(2)} \otimes I_3) U_{2,3}^\dagger (I_2 \otimes b_3) U_{2,3}\bigr]$, swap symmetry gives $e_{T,\mathrm{odd}} = 2\,\mathrm{Re}\,\langle \phi | \tilde b^\dagger \otimes \tilde b | \phi \rangle$. Since $U$ conserves $n_2 + n_3$ and $\rho_1$ is diagonal, $\tilde b$ lowers particle number by $1$, so only $\alpha_0 := \langle 0 | \tilde b | 1 \rangle$ and $\alpha_1 := \langle 1 | \tilde b | 2 \rangle$ enter. Summing over the occupation $x \in \{0, 1, 2\}$ of site $2$ (weights $s^2/2, c^2, s^2/2$),
$$\alpha_0 = \frac{s^2}{2} \cdot 1 + c^2 \cdot c + \frac{s^2}{2} \cdot \frac{c + 1}{2} = \frac{4c^3 + c s^2 + 3 s^2}{4}, \qquad \alpha_1 = \frac{s^2}{2} \cdot \sqrt{2}\,\frac{c + 1}{2} + c^2 \cdot \sqrt{2}\, c + \frac{s^2}{2} \cdot \sqrt{2} = \sqrt{2}\, \alpha_0.$$
Hence $e_{T,\mathrm{odd}} = 2 \cdot \frac{cs}{\sqrt{2}} (2 \alpha_0 \alpha_1) = 4 c s \alpha_0^2 = \frac{1}{4} c s (4c^3 + c s^2 + 3 s^2)^2$. Note that $\alpha_0 = c(1 - s^2) + \frac{c + 3}{4} s^2 = c + \frac{3}{4}(1 - c) s^2 \ge c$, so $e_{T,\mathrm{odd}} \ge 4 c^3 s$. Using $c = \sqrt{1 - s^2} \ge 1 - s^2$ and Bernoulli's inequality $(1 - s^2)^m \ge 1 - m s^2$, we get $e_{T,\mathrm{even}} \ge 4s - 20 s^3 - s^5$ and $e_{T,\mathrm{odd}} \ge 4s - 12 s^3$, so $\frac{1}{2}(e_{T,\mathrm{even}} + e_{T,\mathrm{odd}}) \ge 4s - 16 s^3 - \frac{1}{2} s^5$. Choosing $s = 2g$ for $g \in (0, 1/24]$ (so $s \le 1/12 < 1$ and $16 g^2 < 1$), we obtain for every even $L \ge 6$,
$$\frac{E_{L,L}(g)}{L} \le 4g^2 - g(8g - 128 g^3 - 16 g^5) = -4g^2 + 128 g^4 + 16 g^6 \le -4g^2 + 129 g^4. \tag{53}$$
Sending $L = 2M \to \infty$ completes (11).

*Bounds on $G_g^\pm(1)$ and $\Delta_c(g)$.* Now fix $g \in (0, 1/50]$ and set $h := 10 g^2 \le g/5$, so $g - h \in (0, g) \subset (0, 1/24]$. By concavity of $e_L(s) := E_{L,L}(s)/L$ and (25), $2 G_L(1; g) = -e'_L(g) \ge \frac{e_L(g - h) - e_L(g)}{h}$. Taking $\liminf_{L \to \infty}$ and applying (11) (and using $(g - h)^4 \le g^4$) gives
$$2 G_g^-(1) \ge \frac{-4(g - h)^2 - 3456 g^4 + 4g^2 - 129 g^4}{h} = 8g - 4h - \frac{3585 g^4}{h} = 8g - \left(40 + \frac{3585}{10}\right) g^2 \ge 8g - 400 g^2,$$
so $G_g^-(1) \ge 4g - 200 g^2$. By the same estimate using (52) and (53), $G_L(1; g) \ge 4g - 200 g^2$ holds for every even $L \ge 6$. Together with (51), this proves the first chain in (12).

For the lower bound on $\Delta_c(g)$, note $1 - 6g - 20 g^2 > 0$ on $(0, 1/50]$ and
$$(1 - 12g + 4g^2) - (1 - 6g - 20 g^2)^2 = g^2(8 - 240 g - 400 g^2) \ge g^2\left(8 - \frac{240}{50} - \frac{400}{2500}\right) > 0,$$
so Theorem 1(a) gives $\Delta_c(g) \ge 1 - 6g - 20 g^2$.

For the upper bound on $\Delta_c(g)$, let $L \ge 6$ be even. By (51) and $g \le 1/50$, $G_L(1; g) \le 4g + \frac{6912}{50} g^2 \le 4g + 139 g^2 \le 7g$ (hence also $G_g^+(1) \le 7g$). Since $E_{L,L}(g) \le E_{L,L}(0) = 0$, Lemma 2.2(a) gives $\langle \mathbf{1}_{n_0 = 0} \rangle \le \frac{1}{2}\langle n_0(n_0 - 1) \rangle = \frac{E_{L,L}(g)}{L} + 2g G_L(1; g) \le 14 g^2$, so Lemma 2.2(d) gives $A_L \ge G_L(1; g) - 14 g^2 \ge 4g - 214 g^2$. Since $M_L \ge 1 + G_L(1) + G_L(L - 1) = 1 + 2 G_L(1)$ and $\frac{1}{1+x} \le 1 - x + x^2$ for all $x \ge 0$,
$$\frac{2}{M_L + 1} \le \frac{1}{1 + G_L(1)} \le 1 - G_L(1) + G_L(1)^2 \le 1 - (4g - 200 g^2) + 49 g^2 = 1 - 4g + 249 g^2.$$
Also $\delta_M := M_L - 1 \in [0, 48g]$, so $M_L(M_L + 1) = 2 + 3\delta_M + \delta_M^2 \le 2 + (144 + \frac{2304}{50}) g \le 2(1 + 100 g)$. Setting $y := \max(0, 2g - 107 g^2) \le A_L/2$ and using $\frac{1}{1+u} \ge 1 - u$ for all $u \ge 0$, we have $\frac{A_L}{M_L(M_L+1)} \ge \frac{y}{1 + 100g} \ge y(1 - 100g) \ge 2g - 307 g^2$ (if $2g - 107 g^2 \ge 0$, $(2g - 107 g^2)(1 - 100g) = 2g - 307 g^2 + 10700 g^3 \ge 2g - 307 g^2$; if $2g - 107 g^2 < 0$, then $2g - 307 g^2 < 0 = y(1 - 100g)$). Hence (31) gives
$$E_{L, L+1}(g) + E_{L, L-1}(g) - 2 E_{L, L}(g) \le 1 - 6g + (249 + 307) g^2 = 1 - 6g + 556 g^2.$$

To pass to $\Delta_c(g)$, observe that by (6) at $\mu = \mu_* \in (\mu_-^{\mathrm{MF}}(g), \mu_+^{\mathrm{MF}}(g))$, $E_L^{\mathrm{GC}}(\mu_*) = E_{L,L}(g) - \mu_* L$, so (28) gives $E_{L,L}(g) \le L e(1, g) + 2g G_g^+(1) \le L e(1, g) + 14 g^2$. Next, since $2g \le 1/25 < 1/24 < g_{\mathrm{MF}}$, concavity of $s \mapsto E_{L, L\pm 1}(s)$ and (25) give
$$2g\, G_{L, L\pm 1}(1; g) = -\frac{g}{L} E'_{L, L\pm 1}(g) \le \frac{E_{L, L\pm 1}(g) - E_{L, L\pm 1}(2g)}{L}.$$
Here $E_{L, L+1}(g) \le E_{L, L+1}(0) = 1$ and $E_{L, L+1}(2g) \ge E_{L,L}(2g) + \mu_+^{\mathrm{MF}}(2g) \ge E_{L,L}(2g)$ by (6), while $E_{L, L-1}(g) \le E_{L, L-1}(0) = 0$ and $E_{L, L-1}(2g) \ge E_{L,L}(2g) - \mu_-^{\mathrm{MF}}(2g) \ge E_{L,L}(2g) - 1$. By (52) at $2g$, $-E_{L,L}(2g)/L \le 16 g^2 + 3456 \cdot 16 g^4 \le (16 + \frac{55296}{2500}) g^2 \le 39 g^2$, so $2g G_{L, L\pm 1}(1; g) \le 39 g^2 + \frac{1}{L}$. Finally, by Proposition 2.1(a), (b), and (d) with $\delta = 1/L$,
$$\begin{aligned}
\Delta_c(g) &\le E_{L, L+1}^\circ(g) + E_{L, L-1}^\circ(g) - 2 L e(1, g) \\
&\le \bigl(E_{L, L+1}(g) + E_{L, L-1}(g) - 2 E_{L, L}(g)\bigr) + 2g\bigl(G_{L, L+1}(1; g) + G_{L, L-1}(1; g)\bigr) + 2\bigl(E_{L,L}(g) - L e(1, g)\bigr) \\
&\le 1 - 6g + (556 + 2 \cdot 39 + 28) g^2 + \frac{2}{L} = 1 - 6g + 662 g^2 + \frac{2}{L}.
\end{aligned}$$
Sending $L = 2M \to \infty$ gives $\Delta_c(g) \le 1 - 6g + 662 g^2$, completing the proof of Theorem 1. $\square$

---

## 4. Proof of Theorem 2: Weak-Coupling Bogoliubov Law and Mesoscopic Coherence

Throughout this section, for $e \ge 0$ and $r > 0$, define the Bogoliubov integrand
$$f(e, r) := \sqrt{e(e + 2r)} - e - r = -\frac{r^2}{\sqrt{e(e + 2r)} + e + r} \in [-r, 0). \tag{54}$$
For $e > 0$ and $r > 0$, direct differentiation gives $\partial_r f(e, r) = \frac{e}{\sqrt{e(e + 2r)}} - 1 < 0$ (so $f(e, \cdot)$ is strictly decreasing) and
$$0 < \partial_e f(e, r) = \frac{e + r}{\sqrt{e(e + 2r)}} - 1 = \frac{r^2}{\sqrt{e(e + 2r)}\bigl(e + r + \sqrt{e(e + 2r)}\bigr)} \le \min\!\left(\sqrt{\frac{r}{2e}},\, \frac{r^2}{2 e^2}\right) \tag{55}$$
(using $\sqrt{e(e + 2r)} \ge \max(\sqrt{2er}, e)$ and $e + r + \sqrt{e(e + 2r)} \ge \max(r, 2e)$). Thus $f(\cdot, r)$ is strictly increasing on $[0, \infty)$. Moreover, for any $\gamma > 0$ and $r > 0$, substituting $q = \sqrt{2r/\gamma}\, t$ and noting that $F(t) := \frac{1}{3}(t^2 + 1)^{3/2} - \frac{1}{3} t^3 - \frac{1}{2} t$ satisfies $F'(t) = t\sqrt{t^2 + 1} - t^2 - \frac{1}{2}$, $F(0) = \frac{1}{3}$, and $F(t) = \frac{\frac{3}{4} t^2 + 1}{3((t^2+1)^{3/2} + t^3 + \frac{3}{2} t)} \to 0$ as $t \to \infty$, we obtain
$$\frac{1}{2\pi} \int_0^\infty f(\gamma q^2, r)\, dq = \frac{1}{2\pi} \sqrt{\frac{2r}{\gamma}}\, (2r) \int_0^\infty \left(t\sqrt{t^2 + 1} - t^2 - \frac{1}{2}\right) dt = -\frac{\sqrt{2}}{3\pi} \frac{r^{3/2}}{\sqrt{\gamma}}. \tag{56}$$

### 4.1. Upper bound in Theorem 2(a)

Fix $0 < \rho_{\min} \le \rho_{\max} < \infty$ and $\rho \in [\rho_{\min}, \rho_{\max}] \cap \mathbb{Q}$. For $q \in (0, \pi]$, set $\epsilon(q) := 4g \sin^2(q/2)$,
$$v(q)^2 := \frac{1}{2}\left(\frac{\epsilon(q) + \rho}{\sqrt{\epsilon(q)(\epsilon(q) + 2\rho)}} - 1\right) > 0, \qquad u(q) := \sqrt{1 + v(q)^2},$$
with $v(q) > 0$. Then $u(q) v(q) = \frac{\rho}{2\sqrt{\epsilon(q)(\epsilon(q) + 2\rho)}}$, $0 < v(q)^2 \le u(q) v(q)$ (since $v(q) < u(q)$), and
$$\bigl(\epsilon(q) + \rho\bigr) v(q)^2 - \rho\, u(q) v(q) = \frac{1}{2} f\bigl(\epsilon(q), \rho\bigr). \tag{57}$$
Set $q_0 := g^{-1}$ and $q_1 := \sqrt{\rho/g}$. Choose $g$ large enough (depending only on $\rho_{\min}, \rho_{\max}$) that $g \ge 2$ and $0 < q_0 < q_1 < \pi$. Using $\sin(q/2) \ge q/\pi$ on $[0, \pi]$, we have $\epsilon(q) \ge \frac{4}{\pi^2} g q^2$, so
$$\begin{aligned}
\frac{1}{\pi} \int_{q_0}^{\pi} u(q) v(q)\, dq &\le \frac{1}{\pi} \int_{q_0}^{q_1} \frac{\rho}{2\sqrt{2\rho\, \epsilon(q)}}\, dq + \frac{1}{\pi} \int_{q_1}^{\pi} \frac{\rho}{2 \epsilon(q)}\, dq \\
&\le \frac{\sqrt{\rho}}{4\sqrt{2g}} \ln\frac{q_1}{q_0} + \frac{\pi \rho}{8 g q_1} \le C_{\mathrm{uv}} \frac{\ln g}{\sqrt{g}}
\end{aligned}$$
for a constant $C_{\mathrm{uv}} = C_{\mathrm{uv}}(\rho_{\max})$. Put $\rho_+ := \frac{1}{\pi}\int_{q_0}^\pi v(q)^2\, dq$ and $\alpha := -\frac{1}{\pi}\int_{q_0}^\pi u(q) v(q)\, dq$; then $0 < \rho_+ \le |\alpha| \le C_{\mathrm{uv}} g^{-1/2} \ln g$. Enlarge $g_0$ so that $\rho_+ \le \rho_{\min}/2 \le \rho/2$ for all $g \ge g_0$.

Now let $L = 2M + 1 \ge 3$ be odd, put $q_m := 2\pi m / L$ for $m \in \{-M, \dots, M\}$, and define the canonical Fourier modes $\hat b_{q_m} := L^{-1/2}\sum_{j=1}^L e^{-i q_m j} b_j$, so $b_j = L^{-1/2}\sum_{m=-M}^M e^{i q_m j} \hat b_{q_m}$ and $H_L(g) + 2g\hat N = \sum_{m=-M}^M \epsilon(|q_m|) \hat b_{q_m}^\dagger \hat b_{q_m} + \frac{1}{2}\sum_{j=1}^L (b_j^\dagger)^2 b_j^2$ (with $\epsilon(0) = 0$). Let $S_+ := \{m \in \{1, \dots, M\} : q_m \ge q_0\}$, write $u_m := u(q_m)$, $v_m := v(q_m)$, $r_m := v_m / u_m \in (0, 1)$, and set
$$\rho_{+, L} := \frac{2}{L} \sum_{m \in S_+} v_m^2, \qquad \alpha_L := -\frac{2}{L} \sum_{m \in S_+} u_m v_m.$$
As $L = 2M + 1 \to \infty$ (at fixed $g$), $\rho_{+, L} \to \rho_+ \le \rho/2$ and $\alpha_L \to \alpha$ by Riemann-sum convergence; thus $\rho_{0, L} := \rho - \rho_{+, L} > 0$ for all sufficiently large odd $L$. In the Fock space $\mathcal{F}_L = \bigoplus_{N=0}^\infty \mathcal{H}_{L,N}$, define the normalized product state
$$|\Psi\rangle := |\sqrt{\rho_{0,L} L}\rangle_0 \otimes \left(\bigotimes_{m \in S_+} |\chi_m\rangle\right) \otimes \left(\bigotimes_{m \in \{1, \dots, M\} \setminus S_+} |0\rangle_{q_m} |0\rangle_{-q_m}\right),$$
where $|\sqrt{\lambda}\rangle_0 := e^{-\lambda/2}\sum_{n=0}^\infty \frac{\lambda^{n/2}}{\sqrt{n!}} |n\rangle_0$ and $|\chi_m\rangle := u_m^{-1}\sum_{n=0}^\infty (-r_m)^n |n\rangle_{q_m} |n\rangle_{-q_m}$. Choosing $\eta > 0$ with $e^{2\eta} r_m^2 < 1$ for all $m \in S_+$, the orthogonal projections $P_N : \mathcal{F}_L \to \mathcal{H}_{L,N}$ satisfy
$$\sum_{N=0}^\infty e^{\eta N} \|P_N \Psi\|^2 = e^{\rho_{0,L} L (e^\eta - 1)} \prod_{m \in S_+} \frac{1 - r_m^2}{1 - e^{2\eta} r_m^2} < \infty.$$
In particular $\sum_{N=0}^\infty N^2 \|P_N \Psi\|^2 < \infty$. Since $\|b_j|_{\mathcal{H}_{L,N}}\| \le \sqrt{N}$ and $\|b_j^2|_{\mathcal{H}_{L,N}}\| \le N$, the vectors $\hat b_q \Psi = \sum_{N \ge 1} \hat b_q P_N \Psi$ and $b_j^2 \Psi = \sum_{N \ge 2} b_j^2 P_N \Psi$ converge in $\mathcal{F}_L$ with mutually orthogonal summands, giving
$$\sum_{N=0}^\infty \langle P_N \Psi, (H_L(g) + 2gN) P_N \Psi \rangle = \sum_{m=-M}^M \epsilon(|q_m|) \|\hat b_{q_m} \Psi\|^2 + \frac{1}{2} \sum_{j=1}^L \|b_j^2 \Psi\|^2.$$
(The same $\hat N^2$-bound justifies evaluating all expectations below as $K \to \infty$ limits of the finite-particle truncations restricting each mode to $n \le K$.)

By geometric-series summation (using $u_m^{-2} = 1 - r_m^2$ and $\frac{r_m^2}{1 - r_m^2} = v_m^2$), each $|\chi_m\rangle$ satisfies $\langle \hat b_{\pm q_m}^\dagger \hat b_{\pm q_m} \rangle = v_m^2$, $\langle \hat b_{q_m} \hat b_{-q_m} \rangle = -u_m v_m$, $\|\hat b_{\pm q_m}^2 \chi_m\|^2 = \frac{2 r_m^4}{(1 - r_m^2)^2} = 2 v_m^4$, and $\|\hat b_{q_m} \hat b_{-q_m} \chi_m\|^2 = \frac{r_m^2(1 + r_m^2)}{(1 - r_m^2)^2} = v_m^4 + u_m^2 v_m^2$. Also $\hat b_0 |\Psi\rangle = \sqrt{\rho_{0,L} L}\, |\Psi\rangle$, so $\sum_{N=0}^\infty N \|P_N \Psi\|^2 = L(\rho_{0,L} + \rho_{+,L}) = L \rho$. For each $j$, put $Y_m := L^{-1/2}(e^{i q_m j} \hat b_{q_m} + e^{-i q_m j} \hat b_{-q_m})$ ($m \in S_+$) and $\delta b_j := \sum_{m \in S_+} Y_m$. With $\rho_m := 2 v_m^2 / L$ and $\alpha_m := -2 u_m v_m / L$, we have $\|Y_m \chi_m\|^2 = \rho_m$, $\langle \chi_m, Y_m^2 \chi_m \rangle = \alpha_m$, and (since the three terms of $Y_m^2 = L^{-1}(e^{2 i q_m j} \hat b_{q_m}^2 + e^{-2 i q_m j} \hat b_{-q_m}^2 + 2 \hat b_{q_m} \hat b_{-q_m})$ shift $\hat n_{q_m} - \hat n_{-q_m}$ by $-2, +2, 0$ and are therefore orthogonal on $|\chi_m\rangle$)
$$\|Y_m^2 \chi_m\|^2 = \frac{2 v_m^4 + 2 v_m^4 + 4(v_m^4 + u_m^2 v_m^2)}{L^2} = 2 \rho_m^2 + \alpha_m^2.$$
Because $|\chi_m\rangle$ has even $\hat n_{q_m} + \hat n_{-q_m}$, $Y_m$ flips that parity while $Y_m^2$ preserves it; hence in $(\delta b_j)^2 = \sum_m Y_m^2 + 2 \sum_{m < m'} Y_m Y_{m'}$ the two sums are orthogonal and the $Y_m Y_{m'}$ terms are pairwise orthogonal, yielding
$$\|(\delta b_j)^2 \Psi\|^2 = \sum_{m \in S_+} (2 \rho_m^2 + \alpha_m^2) + \sum_{m \ne m'} \alpha_m \alpha_{m'} + 4 \sum_{m < m'} \rho_m \rho_{m'} = \alpha_L^2 + 2 \rho_{+, L}^2.$$
Since all $\hat b_q$ commute and $\hat b_{\pm q_m} \Psi = 0$ for $m \notin S_+ \cup \{0\}$, we have $b_j^2 \Psi = (\rho_{0,L} + 2\sqrt{\rho_{0,L}}\, \delta b_j + (\delta b_j)^2)\Psi$. By total-parity orthogonality of $\delta b_j \Psi$ to $\Psi$ and $(\delta b_j)^2 \Psi$,
$$\begin{aligned}
\frac{1}{2} \|b_j^2 \Psi\|^2 &= \frac{1}{2}\bigl((\rho_{0,L} + \alpha_L)^2 + 4 \rho_{0,L} \rho_{+,L} + 2 \rho_{+,L}^2\bigr) \\
&= \frac{1}{2}\rho^2 + \rho(\rho_{+,L} + \alpha_L) + \frac{1}{2}(\alpha_L - \rho_{+,L})^2 - \rho_{+,L}^2.
\end{aligned}$$
By Proposition 2.1(b)–(c) with $\mu := \partial_\rho^+ e(\rho, g)$, $E_{L,N}(g) \ge L e(\rho, g) + \mu(N - L\rho) - 2g N/L$ for all $N \ge 0$. Weighting by $\|P_N \Psi\|^2$, dividing by $L$, and using (57) yields
$$e(\rho, g) + 2g\rho - \frac{2g\rho}{L} \le \frac{1}{2}\rho^2 + \frac{1}{L} \sum_{m \in S_+} f\bigl(\epsilon(q_m), \rho\bigr) + \frac{1}{2}(\alpha_L - \rho_{+,L})^2.$$
Sending $L = 2M + 1 \to \infty$, noting $\frac{1}{2}(\alpha - \rho_+)^2 \le 2 |\alpha|^2 \le 2 C_{\mathrm{uv}}^2 (\ln g)^2 / g$, and using $\epsilon(q) \le g q^2$ (so $f(\epsilon(q), \rho) \le f(g q^2, \rho)$), (54), and (56), we get
$$\begin{aligned}
\frac{1}{2\pi} \int_{q_0}^{\pi} f\bigl(\epsilon(q), \rho\bigr)\, dq &\le \frac{1}{2\pi} \int_0^\infty f(g q^2, \rho)\, dq + \frac{1}{2\pi} \int_0^{q_0} \rho\, dq + \frac{1}{2\pi} \int_\pi^\infty \frac{\rho^2}{2 g q^2}\, dq \\
&= -\frac{\sqrt{2}}{3\pi} \frac{\rho^{3/2}}{\sqrt{g}} + \frac{\rho}{2\pi g} + \frac{\rho^2}{4\pi^2 g}.
\end{aligned}$$
This proves the upper bound in (13).

### 4.2. Neumann cosine basis, sub-box bound, and coarse-mode Heisenberg bound

For any integer $L' \ge 1$, define $u_0^{(L')}(j) := (L')^{-1/2}$ and, for $1 \le r \le L' - 1$,
$$u_r^{(L')}(j) := \sqrt{\frac{2}{L'}} \cos\!\left(\frac{\pi r (j - 1/2)}{L'}\right), \qquad j \in \{1, \dots, L'\}.$$
Extending the formula to $j = 0$ and $j = L' + 1$ gives $u_r^{(L')}(0) = u_r^{(L')}(1)$ and $u_r^{(L')}(L' + 1) = u_r^{(L')}(L')$, so $u_r^{(L')}$ is an eigenvector of the real symmetric Neumann Laplacian on $\{1, \dots, L'\}$ with eigenvalue $\lambda_r^{(L')} := 4\sin^2\!\bigl(\frac{\pi r}{2 L'}\bigr)$. The $L'$ eigenvalues $0 = \lambda_0^{(L')} < \lambda_1^{(L')} < \dots < \lambda_{L'-1}^{(L')}$ are distinct, and $\|u_r^{(L')}\|_2^2 = \frac{1}{L'}\sum_{j=1}^{L'} \bigl(1 + \cos(\frac{2\pi r(j - 1/2)}{L'})\bigr) = 1$ for $1 \le r \le L' - 1$, so $\{u_r^{(L')}\}_{r=0}^{L'-1}$ is an orthonormal basis of $\mathbb{R}^{L'}$. Setting $a_r := \sum_{j=1}^{L'} u_r^{(L')}(j) b_j$ gives canonical bosonic modes with $T_{L'}^{\mathrm{Neu}}(h) = \sum_{r=1}^{L'-1} h \lambda_r^{(L')} a_r^\dagger a_r$. Also $\lambda_r^{(L')} \ge \frac{4 r^2}{(L')^2}$ since $\sin t \ge \frac{2}{\pi} t$ on $[0, \pi/2]$.

**Lemma 4.1 (Canonical sub-box lower bound).**
Let $\ell_1 \ge 1$ be an integer and let $h > 0$. On $\mathcal{H}_{\ell_1, N}$:
1. For all integers $0 \le N \le h / \ell_1$, $T_{\ell_1}^{\mathrm{Neu}}(h) + V_{\ell_1} \ge \frac{N(N - 1)}{2\ell_1} - \frac{N^2}{4h}$.
2. For every $\rho > 0$ satisfying $2 \rho \ell_1^2 \le h$ and *all* integers $N \ge 0$,
   $$T_{\ell_1}^{\mathrm{Neu}}(h) + V_{\ell_1} \ge \frac{N(N - 1)}{2\ell_1} - \frac{\rho^2 \ell_1^2}{2h} - \frac{2 \ell_1^2}{h}\, \frac{(N - \rho \ell_1)^2}{\ell_1}. \tag{58}$$

*Proof.* If $\ell_1 = 1$, then $V_1 = \frac{N(N-1)}{2}$ and both claims are immediate; if $N = 0$, claim 1 is trivial. Assume $\ell_1 \ge 2$ and $1 \le N \le h / \ell_1$. Write $u_k = u_k^{(\ell_1)}$, $\lambda_k = \lambda_k^{(\ell_1)}$, $\hat n_k = a_k^\dagger a_k$, $\hat N_+ = \sum_{k=1}^{\ell_1 - 1} \hat n_k = N - \hat n_0$, and $b_j = \ell_1^{-1/2} a_0 + \phi_j$ with $\phi_j := \sum_{k=1}^{\ell_1 - 1} u_k(j) a_k$. Then $[a_0, \phi_j] = [a_0, \phi_j^\dagger] = 0$, $\sum_j \phi_j = 0$, and $\sum_j \phi_j^2 = \sum_{k=1}^{\ell_1 - 1} a_k^2$ by real orthonormality. Writing $b_j^2 = \ell_1^{-1} a_0^2 + X_j$ with $X_j := \frac{2}{\sqrt{\ell_1}} a_0 \phi_j + \phi_j^2$, dropping $X_j^\dagger X_j \ge 0$, and summing over $j$ gives
$$V_{\ell_1} = \frac{1}{2} \sum_{j=1}^{\ell_1} (b_j^\dagger)^2 b_j^2 \ge \frac{\hat n_0(\hat n_0 - 1)}{2\ell_1} + \frac{1}{2\ell_1} \sum_{k=1}^{\ell_1 - 1} \bigl((a_0^\dagger)^2 a_k^2 + (a_k^\dagger)^2 a_0^2\bigr).$$
Here $\hat n_0(\hat n_0 - 1) = (N - \hat N_+)(N - \hat N_+ - 1) = N(N - 1) - 2 N \hat N_+ + \hat N_+^2 + \hat N_+ \ge N(N - 1) - 2 N \hat N_+$. For each $k \in \{1, \dots, \ell_1 - 1\}$, put $t_k := \frac{\ell_1 h \lambda_k}{N} \ge \frac{4 k^2 h}{\ell_1 N} \ge 4 k^2 \ge 4$ and $Z_k := \sqrt{t_k}\, a_0^\dagger a_k + t_k^{-1/2} a_k^\dagger a_0$. Since $Z_k^\dagger Z_k \ge 0$ and $[a_0, a_k^\dagger] = 0$,
$$(a_0^\dagger)^2 a_k^2 + (a_k^\dagger)^2 a_0^2 \ge -t_k (\hat n_0 + 1) \hat n_k - t_k^{-1} \hat n_0 (\hat n_k + 1) \ge -N(t_k + t_k^{-1}) \hat n_k - \frac{N}{t_k},$$
where we used $(\hat n_0 + 1)\hat n_k \le N \hat n_k$ (both vanish when $\hat n_k = 0$, and $\hat n_0 + 1 \le N - \hat n_k + 1 \le N$ when $\hat n_k \ge 1$) and $\hat n_0 \le N$. Combining with $T_{\ell_1}^{\mathrm{Neu}}(h) = \sum_{k=1}^{\ell_1 - 1} \frac{N t_k}{\ell_1} \hat n_k$,
$$T_{\ell_1}^{\mathrm{Neu}}(h) + V_{\ell_1} \ge \frac{N(N - 1)}{2\ell_1} + \sum_{k=1}^{\ell_1 - 1} \frac{N}{\ell_1}\left(\frac{t_k}{2} - 1 - \frac{1}{2 t_k}\right) \hat n_k - \sum_{k=1}^{\ell_1 - 1} \frac{N^2}{2 \ell_1^2 h \lambda_k}.$$
Since $t_k \ge 4$, $\frac{t_k}{2} - 1 - \frac{1}{2 t_k} \ge 2 - 1 - \frac{1}{8} > 0$. Since $\lambda_k \ge 4 k^2 / \ell_1^2$ and $\sum_{k=1}^\infty k^{-2} \le 1 + \sum_{k=2}^\infty \frac{1}{k(k-1)} = 2$, the last sum is at most $\frac{N^2}{8h} \cdot 2 = \frac{N^2}{4h}$, proving claim 1.

For claim 2, if $0 \le N \le h / \ell_1$, then $N^2 \le 2 \rho^2 \ell_1^2 + 2(N - \rho \ell_1)^2$, so $\frac{N^2}{4h} \le \frac{\rho^2 \ell_1^2}{2h} + \frac{\ell_1}{2h} \frac{(N - \rho \ell_1)^2}{\ell_1} \le \frac{\rho^2 \ell_1^2}{2h} + \frac{2\ell_1^2}{h} \frac{(N - \rho \ell_1)^2}{\ell_1}$. If $N > h / \ell_1$, then $\rho \ell_1 \le \frac{h}{2\ell_1} < \frac{N}{2}$, so $N - \rho \ell_1 > \frac{N}{2}$ and hence $\frac{2\ell_1^2}{h} \frac{(N - \rho \ell_1)^2}{\ell_1} > \frac{\ell_1 N^2}{2h} > \frac{N}{2}$; thus $T_{\ell_1}^{\mathrm{Neu}}(h) + V_{\ell_1} \ge V_{\ell_1} \ge \frac{N^2}{2\ell_1} - \frac{N}{2} \ge \frac{N(N-1)}{2\ell_1} - \frac{2\ell_1^2}{h} \frac{(N - \rho \ell_1)^2}{\ell_1}$, giving (58). $\square$

Next, let $\ell = m \ell_1$ with integers $m \ge 2$ and $\ell_1 \ge 1$, and partition $\{1, \dots, \ell\}$ into $m$ sub-boxes $S_s := \{(s - 1)\ell_1 + 1, \dots, s \ell_1\}$ ($1 \le s \le m$). For $k \in \{0, \dots, m - 1\}$, define the piecewise-constant coarse Neumann-cosine vector $w_k \in \mathbb{R}^\ell$ by $w_k(j) := \ell_1^{-1/2} u_k^{(m)}(s)$ for $j \in S_s$. Then $\{w_k\}_{k=0}^{m-1}$ is orthonormal in $\mathbb{R}^\ell$ with $w_0 = u_0^{(\ell)}$. Writing $j = (s - 1)\ell_1 + t$ ($1 \le t \le \ell_1$), so $j - \frac{1}{2} = (s - \frac{1}{2})\ell_1 + (t - \frac{\ell_1 + 1}{2})$, the symmetry $t \mapsto \ell_1 + 1 - t$ cancels the sine term and gives, for every $r \in \{1, \dots, \ell - 1\}$,
$$\sum_{t=1}^{\ell_1} \cos\!\left(\frac{\pi r (j - 1/2)}{\ell}\right) = \cos\!\left(\frac{\pi r (s - 1/2)}{m}\right) \sum_{t=1}^{\ell_1} \cos\!\left(\frac{\pi r (t - (\ell_1 + 1)/2)}{\ell}\right).$$
Writing $r = 2 m q + r'$ ($0 \le r' < 2m$), we have $\cos(\frac{\pi r (s - 1/2)}{m}) = (-1)^q \cos(\frac{\pi r' (s - 1/2)}{m})$, which vanishes if $r' = m$ and equals $-(-1)^q \cos(\frac{\pi(2m - r')(s - 1/2)}{m})$ if $m < r' < 2m$. By orthogonality of $\{u_k^{(m)}\}_{k=0}^{m-1}$, for each $k \in \{1, \dots, m - 1\}$ we have $w_k \in \mathrm{span}\{u_r^{(\ell)} : r \in J_k\}$, where $J_k := \{r \in \{1, \dots, \ell - 1\} : r \equiv \pm k \pmod{2m}\}$. Since $J_1, \dots, J_{m-1}$ are pairwise disjoint and $\min J_k = k$, for any nondecreasing sequence $0 \le \mu_1 \le \dots \le \mu_{\ell - 1}$,
$$\sum_{r=1}^{\ell - 1} \mu_r |u_r^{(\ell)}\rangle\langle u_r^{(\ell)}| \ge \sum_{k=1}^{m-1} \mu_k \sum_{r \in J_k} |u_r^{(\ell)}\rangle\langle u_r^{(\ell)}| \ge \sum_{k=1}^{m-1} \mu_k |w_k\rangle\langle w_k|.$$
Second-quantizing this positive semidefinite matrix inequality (if $A = B^\dagger B$, then $\sum_{i,j} A_{ij} b_i^\dagger b_j = \sum_p (\sum_i B_{pi} b_i)^\dagger (\sum_j B_{pj} b_j) \ge 0$), with $a_r := \sum_j u_r^{(\ell)}(j) b_j$ and $c_k := \sum_j w_k(j) b_j$, gives
$$\sum_{r=1}^{\ell - 1} \mu_r a_r^\dagger a_r \ge \sum_{k=1}^{m-1} \mu_k c_k^\dagger c_k. \tag{59}$$
Also, setting $N_s := \sum_{j \in S_s} n_j$ and $A_k := \sum_{j=1}^\ell w_k(j) n_j = \sum_{s=1}^m u_k^{(m)}(s) \frac{N_s}{\sqrt{\ell_1}}$, Parseval's identity on $\mathcal{H}_{\ell, N}$ (with $\rho_a := N / \ell$) gives
$$\sum_{k=1}^{m-1} A_k^2 = \sum_{s=1}^m \frac{N_s^2}{\ell_1} - \frac{N^2}{\ell} = \sum_{s=1}^m \frac{(N_s - \rho_a \ell_1)^2}{\ell_1}. \tag{60}$$

**Lemma 4.2 (Coarse-mode Heisenberg and AM–GM bound).**
Let $\ell = m \ell_1$ ($m \ge 2$, $\ell_1 \ge 1$), $N \ge 1$, and let $\psi \in \mathcal{H}_{\ell, N}$ be a unit vector with $\bar n_0 := \langle \psi, c_0^\dagger c_0 \psi \rangle > 0$. Put $\bar n_k := \langle \psi, c_k^\dagger c_k \psi \rangle$, $S_k := \langle \psi, A_k^2 \psi \rangle$, $c := \bar n_0 / N \in (0, 1]$, and $\rho_0 := \bar n_0 / \ell$. For each $k \in \{1, \dots, m - 1\}$, set $\delta_k := \bar n_k / \bar n_0$ and
$$\gamma_k := \begin{cases} \delta_k + \sqrt{\bar n_{2k} / (2 \bar n_0)} & \text{if } 2k < m, \\ \delta_k & \text{if } 2k = m, \\ \delta_k + \sqrt{\bar n_{2m - 2k} / (2 \bar n_0)} & \text{if } 2k > m. \end{cases}$$
Then for all $\tilde\epsilon_k \ge 0$ and $U' > 0$, writing $e_k := c \tilde\epsilon_k$,
$$\tilde\epsilon_k \bar n_k + \frac{U'}{2} S_k \ge \frac{1}{2}\bigl(\sqrt{e_k(e_k + 2 U' \rho_0)} - e_k\bigr) - e_k \delta_k - 2 U' \rho_0 \gamma_k. \tag{61}$$

*Proof.* Put $\alpha_k := \max(0, 1 - \delta_k)$ and $\beta_k := \max(0, 1 - \gamma_k)$. If $e_k = 0$, the right-hand side of (61) is $\le 0$. If $\alpha_k = 0$, then $\gamma_k \ge \delta_k \ge 1$, and since $\sqrt{e_k(e_k + 2 U' \rho_0)} - e_k \le U' \rho_0$, the right-hand side is at most $\frac{1}{2} U' \rho_0 - 2 U' \rho_0 < 0 \le \tilde\epsilon_k \bar n_k + \frac{U'}{2} S_k$.

Assume now $e_k > 0$ and $\alpha_k > 0$. Define the Hermitian operators $P_k := \frac{i}{\sqrt{2}}(c_0^\dagger c_k - c_k^\dagger c_0)$ and $Q_k := \frac{1}{\sqrt{2}}(c_0^\dagger c_k + c_k^\dagger c_0)$ on $\mathcal{H}_{\ell, N}$, and write $\hat m_r := c_r^\dagger c_r$. Since $[c_0, c_k^\dagger] = 0$ and $(2 \hat m_0 + 1) \hat m_k \le 2 N \hat m_k$ on $\mathcal{H}_{\ell, N}$ (when $\hat m_k \ge 1$, $\hat m_0 \le N - 1$),
$$P_k^2 + Q_k^2 = \hat m_0(\hat m_k + 1) + (\hat m_0 + 1)\hat m_k = \hat m_0 + (2 \hat m_0 + 1)\hat m_k \le \hat m_0 + 2 N \hat m_k.$$
Setting $p_k := 2 \langle P_k^2 \rangle / \bar n_0$ and $q_k := 2 \langle Q_k^2 \rangle / \bar n_0$, we get $p_k + q_k \le 2 + \frac{4}{c} \bar n_k$. Next, $[Q_k, P_k] = i [c_k^\dagger c_0, c_0^\dagger c_k] = i(\hat m_k - \hat m_0)$, so by Cauchy–Schwarz ($4 \langle P_k^2 \rangle \langle Q_k^2 \rangle \ge |\langle [Q_k, P_k] \rangle|^2$), $p_k q_k \ge \alpha_k^2 > 0$; in particular $p_k > 0$.

For $[A_k, P_k]$, note $[A_k, c_0^\dagger] = \ell^{-1/2} c_k^\dagger$ and $[A_k, c_k] = -\sum_{j=1}^\ell w_k(j)^2 b_j$. On $S_s$,
$$w_k(j)^2 = \frac{1}{\ell}\left(1 + \cos\!\left(\frac{2\pi k (s - 1/2)}{m}\right)\right) = \frac{1}{\sqrt{\ell}} w_0(j) + \frac{\sigma_k}{\sqrt{2\ell}} w_{r(k)}(j),$$
where $(\sigma_k, r(k)) = (+1, 2k)$ if $2k < m$, $\sigma_k = 0$ (no second term) if $2k = m$, and $(\sigma_k, r(k)) = (-1, 2m - 2k)$ if $2k > m$. Hence $[A_k, c_0^\dagger c_k] = \ell^{-1/2}(\hat m_k - \hat m_0) - \frac{\sigma_k}{\sqrt{2\ell}} c_0^\dagger c_{r(k)}$, and since $[A_k, c_k^\dagger c_0] = -[A_k, c_0^\dagger c_k]^\dagger$,
$$[A_k, P_k] = i \sqrt{\frac{2}{\ell}} \left(\hat m_k - \hat m_0 - \frac{\sigma_k}{2\sqrt{2}}\bigl(c_0^\dagger c_{r(k)} + c_{r(k)}^\dagger c_0\bigr)\right).$$
Since $|\mathrm{Re}\,\langle c_0^\dagger c_{r(k)} \rangle| \le \sqrt{\bar n_0 \bar n_{r(k)}}$, we obtain $|\langle [A_k, P_k] \rangle| \ge \sqrt{2/\ell}\, \bar n_0 \beta_k$, so $4 \langle P_k^2 \rangle S_k \ge \frac{2}{\ell} \bar n_0^2 \beta_k^2$, i.e., $p_k S_k \ge \rho_0 \beta_k^2$.

Using $\tilde\epsilon_k \bar n_k = \frac{e_k}{4} \cdot \frac{4}{c} \bar n_k \ge \frac{e_k}{4}(p_k + q_k - 2)$, $q_k \ge \alpha_k^2 / p_k$, $S_k \ge \rho_0 \beta_k^2 / p_k$, and AM–GM,
$$\tilde\epsilon_k \bar n_k + \frac{U'}{2} S_k \ge \frac{e_k}{4} p_k + \frac{e_k \alpha_k^2 + 2 U' \rho_0 \beta_k^2}{4 p_k} - \frac{e_k}{2} \ge \frac{1}{2}\sqrt{e_k(e_k \alpha_k^2 + 2 U' \rho_0 \beta_k^2)} - \frac{e_k}{2}.$$
Finally, writing $X := e_k(e_k + 2 U' \rho_0) \ge e_k^2$ and $Y := e_k(e_k \alpha_k^2 + 2 U' \rho_0 \beta_k^2) \ge 0$, and using $1 - \alpha_k^2 \le 2\delta_k$ and $1 - \beta_k^2 \le 2\gamma_k$ (valid for all $\delta_k, \gamma_k \ge 0$),
$$\frac{1}{2}(\sqrt{X} - \sqrt{Y}) \le \frac{X - Y}{2\sqrt{X}} \le \frac{e_k^2 (2\delta_k) + 2 e_k U' \rho_0 (2\gamma_k)}{2 e_k} = e_k \delta_k + 2 U' \rho_0 \gamma_k,$$
which proves (61). $\square$

### 4.3. Weighted lower bound and completion of Theorem 2

Fix $0 < \rho_{\min} \le \rho_{\max} < \infty$ and $\rho \in [\rho_{\min}, \rho_{\max}] \cap \mathbb{Q}$. Set $c_0 := \frac{1}{6\sqrt{\max(3\rho_{\max}, 1)}}$ and define the integer scales
$$\ell_1 := \lfloor g^{3/10} \rfloor, \qquad q_* := \lfloor c_0 g^{1/5} \rfloor, \qquad \ell_0 := q_* \ell_1, \qquad m_0 := \lfloor g^{1/10} \rfloor, \qquad m := m_0 q_*, \qquad \ell := m \ell_1 = m_0 \ell_0,$$
together with $\varepsilon := g^{-1/10}$ and $\theta_r := \frac{1}{2r}$ ($1 \le r \le \ell - 1$). Throughout, $C, C_0, C_1, \dots$ denote finite positive constants depending only on $\rho_{\min}, \rho_{\max}$. For $g$ sufficiently large, $\ell_1, q_*, m_0 \ge 2$ (hence $\frac{1}{2} g^{3/10} \le \ell_1 \le g^{3/10}$, $\frac{c_0}{4} g^{1/2} \le \ell_0 \le c_0 g^{1/2}$, and $\frac{c_0}{8} g^{3/5} \le \ell \le c_0 g^{3/5}$), $\varepsilon \le \frac{1}{2}$, and $\ell / \sqrt{g} \ge 1$. On $\{1, \dots, \ell\}$, write $\epsilon_r := g \lambda_r^{(\ell)} = 4g\sin^2(\frac{\pi r}{2\ell})$ and define
$$W_\ell := (1 - \varepsilon) \sum_{r=1}^{\ell - 1} \theta_r \epsilon_r a_r^\dagger a_r \ge 0, \qquad \widetilde H_\ell := T_\ell^{\mathrm{Neu}}(g) - W_\ell + V_\ell.$$
We claim that for all $g \ge g_0(\rho_{\min}, \rho_{\max})$, all $N \ge 0$, and every unit vector $\psi \in \mathcal{H}_{\ell, N}$,
$$\langle \psi, (\widetilde H_\ell - \rho N) \psi \rangle \ge \ell \left(-\frac{1}{2}\rho^2 - \frac{\sqrt{2}}{3\pi} \frac{\rho^{3/2}}{\sqrt{g}} - C_1 g^{-3/5}\right). \tag{62}$$

Put $\rho_a := N / \ell \ge 0$ and $K_\psi := \langle \psi, T_\ell^{\mathrm{Neu}}(g) \psi \rangle$. Since $1 - \theta_r \ge \frac{1}{2}$, we have $T_\ell^{\mathrm{Neu}}(g) - W_\ell \ge \frac{1}{2} T_\ell^{\mathrm{Neu}}(g) = \frac{1}{4} T_\ell^{\mathrm{Neu}}(g) + \frac{1}{4} T_\ell^{\mathrm{Neu}}(g)$. Drop the inter-block bonds of the second $\frac{1}{4} T_\ell^{\mathrm{Neu}}(g)$ to split $\{1, \dots, \ell\}$ into $m_0$ blocks of length $\ell_0$, and apply Lemma 4.1(2) with $h = g/4$ and reference density $\rho$: note $2 \rho \ell_0^2 \le 2 \rho_{\max} c_0^2 g \le \frac{g}{54} < \frac{g}{4}$ and $\frac{2\ell_0^2}{g/4} \le 8 c_0^2 \le \frac{2}{9} < \frac{1}{4}$. Using $\frac{N_b^2}{2\ell_0} - \rho N_b = -\frac{1}{2}\rho^2 \ell_0 + \frac{(N_b - \rho\ell_0)^2}{2\ell_0}$, Cauchy–Schwarz $\sum_{b=1}^{m_0} \frac{(N_b - \rho\ell_0)^2}{\ell_0} \ge \ell(\rho_a - \rho)^2$, and $\frac{\rho_a}{2\ell_0} \le \frac{\rho}{2\ell_0} + \frac{1}{8}(\rho_a - \rho)^2 + \frac{1}{2\ell_0^2}$, we get
$$\langle \psi, (\widetilde H_\ell - \rho N) \psi \rangle \ge \frac{1}{4} K_\psi + \ell \left(-\frac{1}{2}\rho^2 + \frac{1}{8}(\rho_a - \rho)^2 - \frac{C_0}{\sqrt{g}}\right),$$
where $C_0 := \frac{2\rho_{\max}}{c_0} + \frac{8}{c_0^2} + 2 \rho_{\max}^2 c_0$. For $g \ge g_0$ with $\frac{1}{8} g^{-1/4} \ge C_0 g^{-1/2}$, if either $|\rho_a - \rho| \ge g^{-1/8}$ or $K_\psi > 4 C_0 \ell / \sqrt{g}$, then $\langle \psi, (\widetilde H_\ell - \rho N) \psi \rangle \ge -\frac{1}{2}\rho^2 \ell$, so (62) holds immediately.

Assume therefore that $|\rho_a - \rho| < g^{-1/8}$ and $K_\psi \le 4 C_0 \ell / \sqrt{g}$. Enlarging $g_0$, we have $\frac{1}{2}\rho_{\min} \le \rho_a \le 2\rho_{\max}$ and $N = \rho_a \ell \ge 1$. Let $\bar N_+ := N - \bar n_0 = \sum_{r=1}^{\ell - 1} \langle a_r^\dagger a_r \rangle$. Since $\epsilon_r \ge \epsilon_1 \ge 4g / \ell^2$,
$$\frac{\bar N_+}{\ell} \le \frac{\ell}{4g} K_\psi \le \frac{C_0 \ell^2}{g^{3/2}} \le C_0 c_0^2 g^{-3/10}.$$
Hence for $g \ge g_0$, $1 - c = \frac{\bar N_+}{\rho_a \ell} \le \frac{2 C_0 c_0^2}{\rho_{\min}} g^{-3/10} \le \frac{1}{2}$, so $c \in [1/2, 1]$, $\bar n_0 \ge \frac{1}{4}\rho_{\min} \ell > 0$, and $\rho_0 = c \rho_a \in [\rho_a/2, \rho_a]$. Also $2 \rho_a \ell_1^2 \le 4 \rho_{\max} g^{3/5} \le g^{9/10} = \varepsilon g$ and $U' := 1 - \frac{4\ell_1^2}{\varepsilon g}$ satisfies $0 < 1 - U' \le 4 g^{-3/10} \le \frac{1}{2}$.

Write $\widetilde H_\ell = (1 - \varepsilon)\sum_{r=1}^{\ell - 1} (1 - \theta_r)\epsilon_r a_r^\dagger a_r + (\varepsilon T_\ell^{\mathrm{Neu}}(g) + V_\ell)$. On the first term, $\mu_r := (1 - \varepsilon)(1 - \theta_r)\epsilon_r$ is positive and strictly increasing in $r$, so (59) bounds it below by $\sum_{k=1}^{m-1} \tilde\epsilon_k c_k^\dagger c_k$ with $\tilde\epsilon_k := \mu_k$. On the second term, dropping inter-block bonds between $S_1, \dots, S_m$, applying Lemma 4.1(2) with $h = \varepsilon g$ and reference density $\rho_a$, and using (60) together with $\frac{N}{2\ell_1} = \frac{m \rho_a}{2} = \frac{\rho_a}{2} + \frac{1}{2}\sum_{k=1}^{m-1} \rho_a$, we get
$$\varepsilon T_\ell^{\mathrm{Neu}}(g) + V_\ell \ge \frac{1}{2}\rho_a^2 \ell - \frac{\rho_a}{2} + \sum_{k=1}^{m-1} \left(\frac{U'}{2} A_k^2 - \frac{\rho_a}{2}\right) - \frac{\rho_a^2 \ell_1}{2 \varepsilon g} \ell.$$
Applying Lemma 4.2 to each $k \in \{1, \dots, m - 1\}$ (with $e_k = c \tilde\epsilon_k$) and dividing by $\ell$,
$$\frac{\langle \psi, \widetilde H_\ell \psi \rangle}{\ell} \ge \frac{1}{2}\rho_a^2 + \frac{1}{2\ell} \sum_{k=1}^{m-1} f(e_k, U' \rho_0) - \mathcal{R}_1 - \mathcal{R}_2 - \mathcal{R}_3 - \mathcal{R}_4,$$
where we bound each remainder as follows (using $\sum_{k=1}^{m-1} \epsilon_k \bar n_k \le K_\psi$ from (59) and $\sum_{k=1}^{m-1} \bar n_k \le \bar N_+$ from orthonormality of $\{w_k\}$):
- $\mathcal{R}_1 := \frac{\rho_a}{2\ell} + \frac{\rho_a^2 \ell_1}{2\varepsilon g} \le C g^{-3/5}$ (since $\ell^{-1} \le C g^{-3/5}$ and $\ell_1 / (\varepsilon g) \le g^{3/10 - 9/10} = g^{-3/5}$);
- $\mathcal{R}_2 := \frac{m - 1}{2\ell}(\rho_a - U' \rho_0) \le \frac{1}{2\ell_1}\bigl((\rho_a - \rho_0) + (1 - U')\rho_0\bigr) \le C g^{-3/10} \cdot g^{-3/10} = C g^{-3/5}$;
- $\mathcal{R}_3 := \frac{1}{\ell}\sum_{k=1}^{m-1} e_k \delta_k + \frac{2 U' \rho_0}{\ell}\sum_{k=1}^{m-1} \delta_k \le \frac{K_\psi}{\ell \bar n_0} + \frac{2 \bar N_+}{\ell^2} \le C(g^{-11/10} + g^{-9/10}) \le C g^{-3/5}$;
- $\mathcal{R}_4 := \frac{2 U' \rho_0}{\ell}\sum_{k \ne m/2} \sqrt{\frac{\bar n_{r(k)}}{2 \bar n_0}}$: each $j \in \{1, \dots, m - 1\}$ equals $r(k)$ for at most two values of $k$, so by Cauchy–Schwarz and $\sum_{j=1}^{m-1} \epsilon_j^{-1} \le \frac{\ell^2}{4g} \sum_{j=1}^\infty j^{-2} \le \frac{\ell^2}{2g}$,
  $$\mathcal{R}_4 \le \frac{2\sqrt{2}\, \rho_0}{\ell \sqrt{\bar n_0}} \left(\sum_{j=1}^{m-1} \epsilon_j \bar n_j\right)^{1/2} \left(\frac{\ell^2}{2g}\right)^{1/2} \le \frac{2 \rho_0}{\sqrt{\bar n_0}} \sqrt{\frac{K_\psi}{g}} \le C g^{-3/4} \le C g^{-3/5}.$$

Now bound $\frac{1}{2\ell}\sum_{k=1}^{m-1} f(e_k, U' \rho_0)$ from below. Put $\tilde g := c(1 - \varepsilon) g \in [g/4, g]$, $p_k := \pi k / \ell \in (0, \pi)$, and $\bar e_k := c(1 - \varepsilon) \epsilon_k = 4 \tilde g \sin^2(p_k / 2)$, so $e_k = (1 - \theta_k) \bar e_k \ge \bar e_k / 2$ and $\frac{g k^2}{\ell^2} \le \frac{4 \tilde g k^2}{\ell^2} \le \bar e_k \le \frac{\pi^2 g k^2}{\ell^2}$.
1. Since $U' \rho_0 \le \rho_a$ and $\partial_r f < 0$, $f(e_k, U' \rho_0) \ge f(e_k, \rho_a)$.
2. By (55) on $[e_k, \bar e_k] \subset [\bar e_k / 2, \bar e_k]$, $f(\bar e_k, \rho_a) - f(e_k, \rho_a) \le \frac{1}{2k}\min\bigl(\sqrt{\rho_a \bar e_k}, \frac{2\rho_a^2}{\bar e_k}\bigr)$. With $k_* := \lceil \ell / \sqrt{g} \rceil \le 2\ell / \sqrt{g}$,
   $$\sum_{k=1}^{m-1} \bigl(f(\bar e_k, \rho_a) - f(e_k, \rho_a)\bigr) \le \sum_{k=1}^{k_*} \frac{\pi \sqrt{\rho_a g}}{2\ell} + \sum_{k = k_* + 1}^\infty \frac{\rho_a^2 \ell^2}{g k^3} \le \pi \sqrt{\rho_a} + \frac{\rho_a^2}{2},$$
   using $\sum_{k > k_*} k^{-3} \le \int_{k_*}^\infty x^{-3}\, dx = \frac{1}{2 k_*^2} \le \frac{g}{2\ell^2}$. Dividing by $2\ell$ gives at most $C g^{-3/5}$.
3. For $t = p_k / 2 \in (0, \pi/2)$, $\sin t \ge t - t^3/6 \ge 0$, so $t^2 - \sin^2 t \le \frac{t^3}{6} \cdot 2t = \frac{t^4}{3}$ and $p_k^2 - 4\sin^2(p_k/2) \le p_k^4 / 12$. Since $\bar e_k \ge \frac{g}{\pi^2} p_k^2$, (55) gives $f(\tilde g p_k^2, \rho_a) - f(\bar e_k, \rho_a) \le \frac{g p_k^4}{12} \cdot \frac{\pi^4 \rho_a^2}{2 g^2 p_k^4} = \frac{\pi^4 \rho_a^2}{24 g}$. Summing over $k < m$ and dividing by $2\ell$ gives at most $C / g \le C g^{-3/5}$.
4. Because $p \mapsto f(\tilde g p^2, \rho_a)$ is increasing and negative on $[0, \infty)$, setting $p_0 := 0$, (56) gives
   $$\frac{1}{2\ell} \sum_{k=1}^{m-1} f(\tilde g p_k^2, \rho_a) \ge \frac{1}{2\pi} \sum_{k=1}^{m-1} \int_{p_{k-1}}^{p_k} f(\tilde g p^2, \rho_a)\, dp \ge \frac{1}{2\pi} \int_0^\infty f(\tilde g p^2, \rho_a)\, dp = -\frac{\sqrt{2}}{3\pi} \frac{\rho_a^{3/2}}{\sqrt{\tilde g}}.$$
5. Since $\tilde g \ge g/4$, $\tilde g^{-1/2} - g^{-1/2} = \frac{g - \tilde g}{\sqrt{g \tilde g}(\sqrt{g} + \sqrt{\tilde g})} \le \frac{2(1 - c(1 - \varepsilon))}{\sqrt{g}} \le \frac{2((1 - c) + \varepsilon)}{\sqrt{g}} \le C g^{-3/5}$.
6. Subtracting $\rho \rho_a$ and using $|\rho_a^{3/2} - \rho^{3/2}| \le \frac{3}{2}\sqrt{2\rho_{\max}}\, |\rho_a - \rho|$ and AM–GM,
   $$\frac{1}{2}(\rho_a - \rho)^2 - \frac{\sqrt{2}}{3\pi\sqrt{g}}(\rho_a^{3/2} - \rho^{3/2}) \ge \frac{1}{2}(\rho_a - \rho)^2 - \frac{\sqrt{\rho_{\max}}}{\pi\sqrt{g}} |\rho_a - \rho| \ge -\frac{\rho_{\max}}{2\pi^2 g} \ge -C g^{-3/5}.$$

Combining steps 1–6 with $\frac{1}{2}\rho_a^2 - \rho \rho_a = -\frac{1}{2}\rho^2 + \frac{1}{2}(\rho_a - \rho)^2$ and $\mathcal{R}_1, \dots, \mathcal{R}_4$ proves (62).

*Proof of Theorem 2(a).* Write $\rho = p/q$ and take $L = k q \ell$, $N = k p \ell$ ($k \ge 1$). By (24), dropping the $k q - 1$ inter-block Neumann bond terms and noting $W_\ell \ge 0$, (62) applied on each of the $k q$ blocks of length $\ell$ yields
$$E_{L, N}^\circ(g) + 2g N - \rho N \ge L \left(-\frac{1}{2}\rho^2 - \frac{\sqrt{2}}{3\pi} \frac{\rho^{3/2}}{\sqrt{g}} - C_1 g^{-3/5}\right).$$
Dividing by $L$, adding $\rho^2$, and sending $k \to \infty$ gives the lower bound in (13).

*Proof of Theorem 2(b).* Apply (13) at $\rho = 1$ (so $g_0, C$ are absolute), and put $\tilde e_L(g) := E_{L,L}(g)/L + 2g$, $\tilde e(g) := e(1, g) + 2g$, and $\varphi(g) := \frac{1}{2} - \frac{\sqrt{2}}{3\pi} g^{-1/2}$. Then $|\tilde e(s) - \varphi(s)| \le C' s^{-3/5}$ for all $s \ge g_0$ (since $(\ln s)^2 / s \le C'' s^{-3/5}$). Choose $g_1 \ge \max(2 g_0, 2^{20})$ so that for $g \ge g_1$, $h := g^{19/20} \le g/2$ and $[g - h, g + h] \subset [g/2, 2g] \subset [g_0, \infty)$. By concavity of $\tilde e_L$ and (25),
$$\frac{\tilde e_L(g + h) - \tilde e_L(g)}{h} \le 2\bigl(1 - G_L(1; g)\bigr) \le \frac{\tilde e_L(g) - \tilde e_L(g - h)}{h}.$$
Taking $\liminf_{L\to\infty}$ and $\limsup_{L\to\infty}$ puts both $2(1 - G_g^+(1))$ and $2(1 - G_g^-(1))$ in $\bigl[\frac{\tilde e(g+h) - \tilde e(g)}{h}, \frac{\tilde e(g) - \tilde e(g-h)}{h}\bigr]$. Since $\varphi'(g) = \frac{1}{3\pi\sqrt{2}} g^{-3/2}$ and $|\varphi''(s)| = \frac{1}{2\pi\sqrt{2}} s^{-5/2} \le 2 g^{-5/2}$ on $[g/2, 2g]$, and $(g/2)^{-3/5} < 2 g^{-3/5}$, Taylor's theorem gives
$$\left|\frac{\tilde e(g \pm h) - \tilde e(g)}{\pm h} - \frac{1}{3\pi\sqrt{2}} g^{-3/2}\right| \le h g^{-5/2} + \frac{4 C' g^{-3/5}}{h} = (1 + 4 C') g^{-31/20}.$$
Dividing by $2$ proves (14). Next, $\langle \Psi_L(g), n_0(n_0 - 1) \Psi_L(g) \rangle = 2 \tilde e_L(g) - 4g(1 - G_L(1; g))$; taking $\liminf$ and $\limsup$ as $L \to \infty$ and using (13), (14), $g^{-3/5} \le g^{-11/20}$, and $\frac{2\sqrt{2}}{3\pi} + \frac{4}{6\pi\sqrt{2}} = \frac{\sqrt{2}}{\pi}$ gives the bound on $\langle n_0(n_0 - 1) \rangle$. Substituting into (29) and noting $\frac{\sqrt{2}}{3\pi} + \frac{\sqrt{2}}{2\pi} = \frac{5}{3\pi\sqrt{2}}$ yields the chemical-potential bounds.

*Proof of Theorem 2(c).* Taking $\liminf_{L\to\infty}$ in Lemma 2.2(a) gives $G_g^-(r) \ge 1 - r^2(1 - G_g^-(1))$ for all $g > 0$ and $r \ge 0$. Now set $\rho = \rho_{\min} = \rho_{\max} = 1$ and $g \ge g_0$. For any $L \ge \max(3, \ell)$, write $L = M \ell + r_0$ with $M \ge 1$ and $0 \le r_0 < \ell$, and partition $C_L$ into $M$ contiguous blocks $B_1, \dots, B_M$ of length $\ell$ and (if $r_0 \ge 1$) a leftover block $B_0$ of length $r_0$. On each site $j \in B_0$, $\frac{1}{2} n_j(n_j - 1) - n_j = \frac{1}{2}(n_j - \frac{3}{2})^2 - \frac{9}{8} \ge -\frac{9}{8}$. By (23), dropping the inter-block Neumann bonds and those inside $B_0$, applying (62) on each $B_a$, and using translation invariance of $\Psi_L(g)$ ($N = L$),
$$M \langle \Psi_L, W_{B_1} \Psi_L \rangle + M \ell \left(-\frac{1}{2} - \frac{\sqrt{2}}{3\pi\sqrt{g}} - C_1 g^{-3/5}\right) - \frac{9}{8} r_0 \le E_{L,L}(g) + 2gL - L.$$
Dividing by $M \ell$, taking $\limsup_{L \to \infty}$ (so $M \ell / L \to 1$ and $r_0 / (M\ell) \to 0$), and combining with the upper bound in (13) gives
$$\limsup_{L \to \infty} \frac{\langle \Psi_L, W_{B_1} \Psi_L \rangle}{\ell} \le C_1 g^{-3/5} + C_2 \frac{(\ln g)^2}{g} \le C_3 g^{-3/5}.$$
Since $(1 - \varepsilon) \theta_r \epsilon_r \ge \frac{1}{2} \cdot \frac{1}{2r} \cdot \frac{4g r^2}{\ell^2} = \frac{g r}{\ell^2}$, we have $\sum_{r=1}^{\ell - 1} r \langle a_{1, r}^\dagger a_{1, r} \rangle \le \frac{\ell^2}{g} \langle W_{B_1} \rangle$. For every $j \in B_1 = \{1, \dots, \ell\}$, since $b_j - \ell^{-1/2} a_{1, 0} = \sum_{r=1}^{\ell - 1} u_r^{(\ell)}(j) a_{1, r}$ and $|u_r^{(\ell)}(j)| \le \sqrt{2/\ell}$, Cauchy–Schwarz gives
$$\|(b_j - \ell^{-1/2} a_{1, 0}) \Psi_L\|^2 \le \frac{2}{\ell} \left(\sum_{r=1}^{\ell - 1} \frac{1}{r}\right) \left(\sum_{r=1}^{\ell - 1} r \langle a_{1, r}^\dagger a_{1, r} \rangle\right) \le 2(1 + \ln \ell) \frac{\ell^2}{g} \frac{\langle W_{B_1} \rangle}{\ell} =: \eta_L,$$
so $\limsup_{L\to\infty} \eta_L \le C_4 g^{-2/5} \ln g$ (as $\ell \le c_0 g^{3/5}$). Hence for every $0 \le t \le \ell - 1$, $\|(b_{1+t} - b_1)\Psi_L\| \le 2\sqrt{\eta_L}$. For any integer $r \ge 0$, write $r = q(\ell - 1) + t$ with $q \in \mathbb{Z}_{\ge 0}$ and $0 \le t < \ell - 1$. By the triangle inequality and translation invariance, $\|(b_r - b_0)\Psi_L\| \le 2(q + 1)\sqrt{\eta_L}$, so
$$1 - G_L(r) = \frac{1}{2} \|(b_r - b_0)\Psi_L\|^2 \le 2(q + 1)^2 \eta_L \le 4(q^2 + 1) \eta_L.$$
Since $\ell - 1 \ge \ell / 2 \ge \frac{c_0}{16} g^{3/5}$, we have $q \le \frac{16 r}{c_0 g^{3/5}}$; taking $\limsup_{L\to\infty}$ yields (15) with an absolute constant $C_5$. Finally, choose $g_2 \ge g_0$ so that $C_5 g^{-2/5} \ln g \le 1/8$ for all $g \ge g_2$, and set $c := (8 C_5)^{-1/2}$; then for $0 \le r \le c\, g^{4/5} (\ln g)^{-1/2}$, $1 - G_g^-(r) \le \frac{1}{8} + \frac{1}{8} = \frac{1}{4}$. $\square$

---

## 5. Proof of Theorem 3: Smooth Susskind–Glogower CPTP Channels

### 5.1. Envelope and single-mode channel estimates

Let $R \ge 2$ be an integer and put $Z_R := \frac{3(R+1)}{8}$, $u_R(j) := Z_R^{-1/2} \sin^2\!\bigl(\frac{\pi j}{R+1}\bigr)$ for $j \in \{1, \dots, R\}$, and $u_R(j) := 0$ elsewhere on $\mathbb{Z}/L\mathbb{Z}$ (with $L \ge R + 3$, so $0$ and $R + 1$ are distinct modulo $L$). Because $R + 1 \ge 3$, $e^{2\pi i/(R+1)} \ne 1$ and $e^{4\pi i/(R+1)} \ne 1$, so summing $\sin^4\theta = \frac{3}{8} - \frac{1}{2}\cos 2\theta + \frac{1}{8}\cos 4\theta$ and $\sin^2\theta = \frac{1}{2} - \frac{1}{2}\cos 2\theta$ over $j = 0, \dots, R$ gives
$$\sum_{j=1}^R u_R(j)^2 = 1, \qquad \left(\sum_{j=1}^R u_R(j)\right)^2 = \frac{(R+1)^2 / 4}{3(R+1) / 8} = \frac{2}{3}(R + 1). \tag{63}$$
Also $\|u_R\|_\infty \le Z_R^{-1/2} = \sqrt{\frac{8}{3(R+1)}} < \frac{2}{\sqrt{R}}$ and $\sum_{j=1}^R u_R(j)^4 \le \|u_R\|_\infty^2 \le \frac{8}{3(R+1)} < \frac{3}{R}$. For $(-\Delta u_R)(j) := 2 u_R(j) - u_R(j - 1) - u_R(j + 1)$: it vanishes for $j \notin \{0, 1, \dots, R + 1\}$; for $1 \le j \le R$, since $u_R(0) = u_R(R+1) = 0$ agrees with $\sin^2(\frac{\pi j}{R+1})$,
$$(-\Delta u_R)(j) = -2 Z_R^{-1/2} \sin^2\!\left(\frac{\pi}{R + 1}\right) \cos\!\left(\frac{2\pi j}{R + 1}\right);$$
and for $j \in \{0, R + 1\}$, $(-\Delta u_R)(j) = -Z_R^{-1/2} \sin^2(\frac{\pi}{R+1})$. Using $\sqrt{8/3} < 2$, $\sin t \le t$, and $\pi^2 < 10$, we get $|(-\Delta u_R)(j)| \le \frac{40}{(R+1)^{5/2}}$ for all $j \in \{0, \dots, R + 1\}$.

Now consider a single bosonic mode with operators $c, c^\dagger$, $\hat n = c^\dagger c$, orthonormal Fock basis $\{|n\rangle\}_{n \ge 0}$, and Susskind–Glogower shifts $E^+ |n\rangle = |n + 1\rangle$, $E^- |n\rangle = |n - 1\rangle$ ($n \ge 1$), $E^- |0\rangle = 0$. Fix an integer $K_0 \ge 2$ and define
$$\theta(n) := \begin{cases} 0 & \text{if } n \le K_0, \\ \frac{\pi(n - K_0)}{2 K_0} & \text{if } K_0 < n < 2 K_0, \\ \frac{\pi}{2} & \text{if } n \ge 2 K_0, \end{cases} \qquad f_1(n) := \sin\theta(n), \qquad f_0(n) := \cos\theta(n).$$
Define two completely positive maps $\mathcal{E}^\pm(\rho) := K_\pm \rho K_\pm^\dagger + K_{\mathrm{id}} \rho K_{\mathrm{id}}^\dagger$ with $K_\pm := E^\pm f_1(\hat n)$ and $K_{\mathrm{id}} := f_0(\hat n)$. Because $f_1(0) = 0$, $K_\pm^\dagger K_\pm + K_{\mathrm{id}}^\dagger K_{\mathrm{id}} = f_1(\hat n)^2 + f_0(\hat n)^2 = I$, so both $\mathcal{E}^+$ and $\mathcal{E}^-$ are trace-preserving (CPTP) and their Heisenberg duals $(\mathcal{E}^\pm)^*(X) = K_\pm^\dagger X K_\pm + f_0(\hat n) X f_0(\hat n)$ are unital. On finite-particle vectors, $(\mathcal{E}^\pm)^*(\hat n) = \hat n \pm f_1(\hat n)^2$. Put $\mathcal{D} := (\mathcal{E}^+)^* + (\mathcal{E}^-)^* - 2\,\mathrm{id}$. Then $\mathcal{D}(I) = 0$, $\mathcal{D}(\hat n) = 0$, $\mathcal{D}(X^\dagger) = \mathcal{D}(X)^\dagger$, and
$$\mathcal{D}\bigl(\hat n(\hat n - 1)\bigr) = f_1(\hat n)^2 \bigl[(\hat n + 1)\hat n + (\hat n - 1)(\hat n - 2) - 2\hat n(\hat n - 1)\bigr] = 2 f_1(\hat n)^2.$$

For $q \in \{1, 2\}$ and an operator $X$ with $X |n\rangle = \varphi(n + 1) |n + q\rangle$ ($n \ge 0$), using $f_1(n + q) f_1(n) + f_0(n + q) f_0(n) = \cos(\theta(n + q) - \theta(n))$ and $f_1(n) = 0$ for $n \le K_0$, we have $\mathcal{D}(X) |n\rangle = h(n) |n + q\rangle$ where, setting $x := n + 1$,
$$h(n) = f_1(n + q) f_1(n)\bigl(\varphi(x + 1) - 2 \varphi(x) + \varphi(x - 1)\bigr) - 2\bigl(1 - \cos(\theta(n + q) - \theta(n))\bigr) \varphi(x)$$
(with the first term understood as $0$ for $n \le K_0$). Thus $\|\mathcal{D}(X)\| = \|\mathcal{D}(X^\dagger)\| = \sup_{n \ge 0} |h(n)|$. Whenever the first term is nonzero, $n \ge K_0 + 1$, so $[x - 1, x + 1] \subset [K_0 + 1, \infty)$ and Taylor's theorem gives $|\varphi(x + 1) - 2\varphi(x) + \varphi(x - 1)| \le \sup_{t \ge K_0} |\varphi''(t)|$. Whenever the second term is nonzero, $n \le 2 K_0 - 1$ (so $x \le 2 K_0$), and since $\theta$ is $\frac{\pi}{2 K_0}$-Lipschitz and $2(1 - \cos\Delta) \le \Delta^2$, the second term is bounded by $\bigl(\frac{q\pi}{2 K_0}\bigr)^2 |\varphi(x)|$. Using $\pi^2 < 10$, $\sqrt{2} < \frac{3}{2}$, and $K_0 \ge 2$:
- For $X = c^\dagger$ ($q = 1$, $g_1(x) = \sqrt{x}$, $|g_1''(t)| = \frac{1}{4 t^{3/2}}$):
  $$\|\mathcal{D}(c^\dagger)\| \le \frac{1}{4 K_0^{3/2}} + \frac{10}{4 K_0^2} \sqrt{2 K_0} \le \frac{0.25 + 3.75}{K_0^{3/2}} \le \frac{6}{K_0^{3/2}}. \tag{64}$$
- For $X = (c^\dagger)^2$ ($q = 2$, $g_2(x) = \sqrt{x(x + 1)}$, $|g_2''(t)| = \frac{1}{4(t(t+1))^{3/2}}$, $2 K_0 + 1 \le \frac{5}{2} K_0$):
  $$\|\mathcal{D}((c^\dagger)^2)\| \le \frac{1}{4 K_0^3} + \frac{10}{K_0^2}(2 K_0 + 1) \le \frac{1 + 25}{K_0} = \frac{26}{K_0}. \tag{65}$$
- For $X = c^\dagger \hat n$ ($q = 1$, $g_3(x) = (x - 1)\sqrt{x}$, $|g_3''(t)| = \frac{3}{4\sqrt{t}} + \frac{1}{4 t^{3/2}} \le \frac{1}{\sqrt{t}}$ for $t \ge 1$):
  $$\|\mathcal{D}(c^\dagger \hat n)\| \le \frac{1}{\sqrt{K_0}} + \frac{10}{4 K_0^2} (2 K_0)\sqrt{2 K_0} \le \frac{1 + 7.5}{\sqrt{K_0}} \le \frac{10}{\sqrt{K_0}}. \tag{66}$$

### 5.2. Proof of Theorem 3(a) and 3(b)

*Proof of (a).* Fix $g > 0$, $R \ge 16$, and $\kappa \in (0, 1]$ with $\kappa R \ge 16$ and $M_R^-(g) \ge \kappa R$. Set $K_0 := \lfloor \kappa R / 8 \rfloor$; then $K_0 \ge 2$, $K_0 > \frac{\kappa R}{8} - 1 \ge \frac{\kappa R}{16}$, and $K_0 \le R$. For an integer $m \ge 2$, take $L := m(R + 1) \ge 2R + 2$ and define the $m$ blocks $B_s := \{(s - 1)(R + 1) + 1, \dots, (s - 1)(R + 1) + R\}$, separated by the single gap sites $s(R + 1)$. On each $B_s$, let $c_s := \sum_{j=1}^R u_R(j) b_{(s-1)(R+1)+j}$ and $\hat n_s := c_s^\dagger c_s$; extending $u_R$ to an orthonormal basis of $\mathbb{C}^R$ factors $\mathcal{F}(B_s) = \mathcal{F}(c_s) \otimes \mathcal{F}_\perp(B_s)$, and we let $\mathcal{E}_s^\pm$ act on $\mathcal{F}(c_s)$ as above and as the identity elsewhere. Set $\rho_L^\pm := (\mathcal{E}_1^\pm \circ \dots \circ \mathcal{E}_m^\pm)(|\Psi_L\rangle\langle\Psi_L|)$. Each $\rho_L^\pm$ is a density operator supported on the finite-dimensional subspace $\bigoplus_{N=0}^{L+m} \mathcal{H}_{L,N}$.

Because the blocks $B_s$ are separated by gap sites, every site and every nearest-neighbor bond of $C_L$ intersects at most one $B_s$. Since each $(\mathcal{E}_s^\pm)^*$ is unital and acts trivially outside $B_s$, translation invariance of $\Psi_L$ gives $\mathrm{Tr}(\rho_L^\pm \hat N) = L \pm m p_L$, where $p_L := \langle \Psi_L, f_1(\hat n_1)^2 \Psi_L \rangle$, and
$$\mathrm{Tr}(\rho_L^+ H_L) + \mathrm{Tr}(\rho_L^- H_L) - 2 E_{L,L}(g) = \sum_{s=1}^m \langle \Psi_L, \mathcal{D}_s(H_L) \Psi_L \rangle = m \langle \Psi_L, \mathcal{D}_1(H_L) \Psi_L \rangle. \tag{67}$$

Write $b_j = u_R(j) c_1 + d_j$ for all $j \in \mathbb{Z}/L\mathbb{Z}$ (so $d_j = b_j$ for $j \notin B_1$, and $[c_1, d_j] = [c_1, d_j^\dagger] = 0$, hence $\mathcal{D}_1(X)$ commutes with all $d_j, d_j^\dagger$). Note $0 \le \hat n_1 \le N_{B_1}$ and $[\hat n_1, N_{B_1}] = 0$, so $\|c_1 \Psi_L\| \le \sqrt{R}$ and, by Lemma 2.2(a), $\langle \hat n_1^2 \rangle \le \langle N_{B_1}^2 \rangle \le 2 R^2$. Thus $\|d_j \Psi_L\| \le \|b_j \Psi_L\| + u_R(j)\|c_1 \Psi_L\| \le 1 + \frac{2}{\sqrt{R}}\sqrt{R} = 3$ for all $j$. Also, for $j \in B_1$, $d_j^2 = b_j^2 - 2 u_R(j) b_j c_1 + u_R(j)^2 c_1^2$; using $\|b_j^2 \Psi_L\| = \sqrt{\langle n_j(n_j - 1) \rangle} \le 1$, $\|c_1^2 \Psi_L\| \le \sqrt{\langle \hat n_1^2 \rangle} \le \sqrt{2} R$, and Cauchy–Schwarz with $\sum_{j=1}^R \|b_j c_1 \Psi_L\|^2 = \langle c_1^\dagger N_{B_1} c_1 \rangle = \langle \hat n_1(N_{B_1} - 1) \rangle \le \langle N_{B_1}^2 \rangle \le 2 R^2$, we get
$$\sum_{j=1}^R \|d_j^2 \Psi_L\| \le R + 2 \left(\sum_{j=1}^R u_R(j)^2\right)^{1/2} \sqrt{2} R + \sqrt{2} R = (1 + 3\sqrt{2}) R < 9 R.$$

For the kinetic term $T_L := H_L - V_L$, since $\mathcal{D}_1(\hat N) = \mathcal{D}_1(\hat n_1) = 0$, expanding $T_L + 2g\hat N = g \sum_j (b_j^\dagger - b_{j+1}^\dagger)(b_j - b_{j+1})$ gives $\mathcal{D}_1(T_L) = \mathcal{D}_1(c_1^\dagger) w_1 + w_1^\dagger \mathcal{D}_1(c_1)$, where $w_1 := g \sum_{j=0}^{R+1} (-\Delta u_R)(j) d_j$. Since $R + 2 \le 2(R + 1)$,
$$\|w_1 \Psi_L\| \le g (R + 2) \cdot \frac{40}{(R + 1)^{5/2}} \cdot 3 \le \frac{240 g}{R^{3/2}},$$
so (64) gives $|\langle \Psi_L, \mathcal{D}_1(T_L) \Psi_L \rangle| \le 2 \|\mathcal{D}_1(c_1^\dagger)\| \|w_1 \Psi_L\| \le \frac{2880 g}{K_0^{3/2} R^{3/2}} \le \frac{3000 g}{K_0^{3/2} R^{3/2}}$.

For $V_L$, only $j \in B_1$ contribute. Writing $u_j := u_R(j)$ and expanding $\frac{1}{2}(u_j^2 (c_1^\dagger)^2 + 2 u_j c_1^\dagger d_j^\dagger + (d_j^\dagger)^2)(u_j^2 c_1^2 + 2 u_j c_1 d_j + d_j^2)$, the terms $2 u_j^2 \hat n_1 d_j^\dagger d_j$ and $\frac{1}{2}(d_j^\dagger)^2 d_j^2$ are annihilated by $\mathcal{D}_1$, leaving
$$\mathcal{D}_1(V_L) = \sum_{j=1}^R \left[u_j^4 f_1(\hat n_1)^2 + \left(u_j^3 \mathcal{D}_1(c_1^\dagger \hat n_1) d_j + \frac{1}{2} u_j^2 \mathcal{D}_1((c_1^\dagger)^2) d_j^2 + u_j d_j^\dagger \mathcal{D}_1(c_1^\dagger) d_j^2 + \mathrm{h.c.}\right)\right].$$
Applying Cauchy–Schwarz and (64)–(66) (with $|\langle \Psi_L, d_j^\dagger \mathcal{D}_1(c_1^\dagger) d_j^2 \Psi_L \rangle| \le \|d_j \Psi_L\| \|\mathcal{D}_1(c_1^\dagger)\| \|d_j^2 \Psi_L\|$ and $\sum_j u_j^3 \le \|u_R\|_\infty \le 2/\sqrt{R}$),
$$\begin{aligned}
|\langle \Psi_L, \mathcal{D}_1(V_L) \Psi_L \rangle| &\le \frac{3}{R} + 2 \cdot \frac{2}{\sqrt{R}} \cdot \frac{10}{\sqrt{K_0}} \cdot 3 + \frac{4}{R} \cdot \frac{26}{K_0} \cdot 9R + 2 \cdot \frac{2}{\sqrt{R}} \cdot 3 \cdot \frac{6}{K_0^{3/2}} \cdot 9R \\
&= \frac{3}{R} + \frac{120}{\sqrt{K_0 R}} + \frac{936}{K_0} + \frac{648 \sqrt{R}}{K_0^{3/2}} \le \frac{1707 \sqrt{R}}{K_0^{3/2}} \le \frac{2000 \sqrt{R}}{K_0^{3/2}},
\end{aligned}$$
since $K_0 \le R$ implies $\frac{1}{R} \le \frac{1}{\sqrt{K_0 R}} \le \frac{1}{K_0} \le \frac{\sqrt{R}}{K_0^{3/2}}$.

Next, because $u_R \ge 0$, $\liminf_{m \to \infty} \langle \Psi_L, \hat n_1 \Psi_L \rangle = \liminf_{m \to \infty} \sum_{i,j=1}^R u_R(i) u_R(j) G_L(|i - j|) \ge M_R^-(g) \ge \kappa R$. Thus for all sufficiently large $m$, $\langle \hat n_1 \rangle \ge \frac{3}{4} \kappa R$. Since $2 K_0 \le \frac{1}{4}\kappa R$, we have $\langle \hat n_1 \mathbf{1}_{\hat n_1 \ge 2 K_0} \rangle \ge \langle \hat n_1 \rangle - 2 K_0 \ge \frac{1}{2}\kappa R$. By Cauchy–Schwarz and $f_1(n) = 1$ for $n \ge 2 K_0$,
$$\frac{\kappa^2 R^2}{4} \le \langle \hat n_1^2 \rangle \langle \mathbf{1}_{\hat n_1 \ge 2 K_0} \rangle \le 2 R^2 p_L, \qquad \text{so} \qquad p_L \ge \frac{\kappa^2}{8}.$$
Applying Proposition 2.1(b)–(c) with $\mu = \partial_\rho^+ e(1, g)$ to $\rho_L^+$ and $\mu = \partial_\rho^- e(1, g)$ to $\rho_L^-$ (noting $H_L$ commutes with $P_N$),
$$\mathrm{Tr}(\rho_L^\pm H_L) \ge L e(1, g) \pm \partial_\rho^\pm e(1, g)\, m p_L - 2g\left(1 \pm \frac{m p_L}{L}\right).$$
Adding the two inequalities and combining with (67) yields
$$m p_L \Delta_c(g) \le m \langle \Psi_L, \mathcal{D}_1(H_L) \Psi_L \rangle + 2\bigl(E_{L,L}(g) - L e(1, g)\bigr) + 4g.$$
Using $\Delta_c(g) \ge 0$ and $p_L \ge \kappa^2 / 8$, dividing by $m \kappa^2 / 8$, and sending $m \to \infty$ (with $L = m(R + 1)$, so $\frac{E_{L,L} - L e(1,g)}{m} = (R + 1)(\frac{E_{L,L}}{L} - e(1, g)) \to 0$), we obtain, with $K_0^{-3/2} \le 64 (\kappa R)^{-3/2}$,
$$\Delta_c(g) \le \frac{8}{\kappa^2} \cdot \frac{64}{\kappa^{3/2}} \left(\frac{2000}{R} + \frac{3000 g}{R^3}\right) \le \frac{2 \times 10^6}{\kappa^{7/2}} \left(\frac{1}{R} + \frac{g}{R^3}\right),$$
since $8 \cdot 64 \cdot 3000 = 1{,}536{,}000 \le 2 \times 10^6$. This proves (16).

*Proof of (b).* Let $g_2, c$ be as in Theorem 2(c), and choose $g_3 \ge g_2$ so that for all $g \ge g_3$, $R := \lfloor c\, g^{4/5} (\ln g)^{-1/2} \rfloor \ge 32$ and $g / R^2 \le 1$ (since $g / R^2 = O(g^{-3/5} \ln g) \to 0$). For $g \ge g_3$, $G_g^-(r) \ge 3/4$ for all $0 \le r \le R$, so (63) gives $M_R^-(g) \ge \frac{3}{4} \cdot \frac{2}{3}(R + 1) > \frac{1}{2} R$. Applying (16) with $\kappa = 1/2$ (so $\kappa R \ge 16$) and noting $R \ge \frac{c}{2} g^{4/5} (\ln g)^{-1/2}$ and $\frac{g}{R^3} \le \frac{1}{R}$ gives $\Delta_c(g) \le C' g^{-4/5}\sqrt{\ln g}$. Also, for $L > R$, $M_L \ge \sum_{r=0}^R G_L(r)$, so $\liminf_{L\to\infty} M_L \ge \frac{3}{4}(R + 1)$ and (31) gives $\limsup_{L\to\infty}(E_{L,L+1} + E_{L,L-1} - 2 E_{L,L}) \le \frac{2}{\frac{3}{4}(R+1) + 1} \le C' g^{-4/5}\sqrt{\ln g}$. For $g \in [2, g_3]$, both quantities are at most $1$ (by (29) and (31) with $M_L \ge 1$), and $g^{-4/5}\sqrt{\ln g} \ge g_3^{-4/5}\sqrt{\ln 2} > 0$, yielding (17). $\square$

---

## 6. Proof of Theorem 4: Structural Reductions

*Proof of (a).* This combines Proposition 2.1(d) and Lemma 2.2(b)–(c).

*Proof of (b).* Fix $g > 0$ and $R \ge 1$. For any $L \ge \max(3, 2R + 1)$, write $L = m R + r_0$ with $m \ge 2$ and $0 \le r_0 < R$. Partition $C_L$ into $m$ contiguous blocks $B_1, \dots, B_m$ of length $R$ and (if $r_0 \ge 1$) one leftover block $B_0$ of length $r_0$, removing $m$ distinct bonds if $r_0 = 0$ and $m + 1$ distinct bonds if $r_0 \ge 1$. By Proposition 2.1(a) and (27), $H_{B_s}^\circ(g) - \bar\mu(g) N_{B_s} \ge R(e(1, g) - \bar\mu(g)) + \frac{\Delta_c(g)}{2} |N_{B_s} - R|$ for each $s \in \{1, \dots, m\}$, and (if $r_0 \ge 1$) $H_{B_0}^\circ(g) - \bar\mu(g) N_{B_0} \ge r_0(e(1, g) - \bar\mu(g))$. Evaluating on $\Psi_L(g)$ (where $\hat N = L$) and using translation invariance gives
$$m \frac{\Delta_c(g)}{2} \langle \Psi_L(g), |N_{[1, R]} - R| \Psi_L(g) \rangle \le \bigl(E_{L,L}(g) - L e(1, g)\bigr) + 2(m + 1) g\, G_L(1).$$
Dividing by $m / 2$ and taking $\limsup_{L \to \infty}$ (since $\frac{E_{L,L} - L e(1,g)}{m} = \frac{L}{m}(\frac{E_{L,L}}{L} - e(1, g)) \to 0$ as $L/m \to R$) yields (19).

*Proof of (c).* First note that for any $g > 0$ and $R \ge 1$, $\liminf_{L\to\infty} M_L \ge 1 + \sum_{r=1}^R G_g^-(r)$, so (31) gives $\limsup_{L\to\infty}(E_{L,L+1} + E_{L,L-1} - 2 E_{L,L}) \le \frac{2}{2 + \sum_{r=1}^R G_g^-(r)}$; if $\sum_{r=1}^\infty G_g^-(r) = \infty$, sending $R \to \infty$ gives $\le 0$.

Now assume $\Delta := \Delta_c(g) > 0$ and fix $R \ge 1$. If $1 \le R < \frac{\pi}{4}\sqrt{g}$, then $\sum_{r=0}^R G_L(r) \le R + 1 \le 2R \le 2\sqrt{\frac{\pi\sqrt{g}}{4}}\sqrt{R} = \sqrt{\pi}\, g^{1/4}\sqrt{R}$. Assume henceforth that $R' := 4R \ge \pi\sqrt{g}$, and take $L \ge \max(R' + 2, 8g / \Delta)$. Define the Dirichlet sine mode $u(j) := \sqrt{\frac{2}{R'+1}} \sin\!\bigl(\frac{\pi j}{R'+1}\bigr)$ for $j \in \{1, \dots, R'\}$ and $u(j) := 0$ elsewhere on $\mathbb{Z}/L\mathbb{Z}$. Then $\sum_{j=1}^{R'} u(j)^2 = 1$, $\|u\|_\infty^2 \le \frac{2}{R'+1} < \frac{2}{R'}$, $\sum_{j=1}^{R'} u(j)^4 < \frac{2}{R'}$, and (since $2 u(j) - u(j-1) - u(j+1) = 4\sin^2(\frac{\pi}{2(R'+1)}) u(j)$ for $1 \le j \le R'$ and $u(0) = u(R'+1) = 0$)
$$\sum_{j=0}^{R'} \bigl(u(j + 1) - u(j)\bigr)^2 = 4\sin^2\!\left(\frac{\pi}{2(R' + 1)}\right) \le \frac{\pi^2}{(R')^2} \le \frac{1}{g}.$$
For each $r \in \{0, \dots, R\}$ and $j \in \{R + 1, \dots, 2R\}$, both $j$ and $j + r$ lie in $\bigl(\frac{4R+1}{4}, \frac{3(4R+1)}{4}\bigr)$, so $\sin(\frac{\pi j}{4R+1}) > \frac{1}{\sqrt{2}}$ and $\sin(\frac{\pi(j+r)}{4R+1}) > \frac{1}{\sqrt{2}}$; thus $\sum_{j=1}^{R'-r} u(j) u(j + r) \ge \frac{R}{4R + 1} \ge \frac{1}{5}$. Since $G_L > 0$,
$$M_{L, R'} := \sum_{i, j = 1}^{R'} u(i) u(j) G_L(|i - j|) \ge \sum_{r=0}^R \left(\sum_{j=1}^{R'-r} u(j) u(j + r)\right) G_L(r) \ge \frac{1}{5} \sum_{r=0}^R G_L(r). \tag{68}$$

Set $a := \sum_{j=1}^{R'} u(j) b_j$, $\hat n_a := a^\dagger a$, and factor $\mathcal{F}_L = \mathcal{F}(a) \otimes \mathcal{F}_\perp$ by extending $u$ to an orthonormal basis of $\mathbb{C}^L$ (extending first within $\mathbb{C}^{R'}$, so $0 \le \hat n_a \le N_{[1, R']}$ and $[\hat n_a, N_{[1, R']}] = 0$). For $\alpha \in \mathbb{R}$ and each Fock state $|k\rangle \in \mathcal{F}(a)$ ($k \ge 0$), define
$$D(\alpha) |k\rangle := e^{-\alpha^2 / 2} \sum_{m=0}^k \frac{(-\alpha)^m}{m!} \sum_{q=0}^\infty \frac{\alpha^q}{q!} (a^\dagger)^q a^m |k\rangle = e^{-\alpha^2/2} e^{\alpha a^\dagger} e^{-\alpha a} |k\rangle.$$
For every $p \ge 0$ and $s \ge 0$, $\sum_{q=0}^\infty (p + q + 1)^s \frac{\alpha^{2q}}{q!} \binom{p+q}{p} < \infty$, so $D(\alpha)|k\rangle$ lies in the rapid-decay subspace $\mathcal{S} := \{\sum_{n \ge 0} c_n |n\rangle : \sum_n (n+1)^s |c_n|^2 < \infty\ \forall s \ge 0\}$, on which $a$ and $a^\dagger$ are well-defined and mutually adjoint. From $[a, (a^\dagger)^q] = q (a^\dagger)^{q-1}$ and $[a^\dagger, a^m] = -m a^{m-1}$ (and $a^{k+1}|k\rangle = 0$), we obtain $a D(\alpha)|k\rangle = D(\alpha)(a + \alpha)|k\rangle$ and $a^\dagger D(\alpha)|k\rangle = D(\alpha)(a^\dagger + \alpha)|k\rangle$ for all $k \ge 0$. Moreover, $\|D(\alpha)|0\rangle\|^2 = e^{-\alpha^2}\sum_{q \ge 0} \alpha^{2q}/q! = 1$, and for $k \ge 1$,
$$\langle D(\alpha)|k\rangle, D(\alpha)|\ell\rangle \rangle = \frac{1}{\sqrt{k}} \langle (a^\dagger - \alpha) D(\alpha)|k-1\rangle, D(\alpha)|\ell\rangle \rangle = \frac{1}{\sqrt{k}} \langle D(\alpha)|k-1\rangle, D(\alpha) a |\ell\rangle \rangle,$$
so induction on $k + \ell$ gives $\langle D(\alpha)|k\rangle, D(\alpha)|\ell\rangle \rangle = \delta_{k, \ell}$. Thus $D(\alpha)$ is isometric on finite-particle vectors.

Set $D_{R'}(\alpha) := D(\alpha) \otimes I_\perp$ and $|\Phi_\alpha\rangle := D_{R'}(\alpha) |\Psi_L\rangle$. Decomposing $\Psi_L = \sum_{k=0}^L |k\rangle_a \otimes |\xi_k\rangle_\perp$, where $|\xi_k\rangle_\perp$ has $\hat N_\perp = L - k$ and $p_k := \|\xi_k\|^2$ ($\sum_{k=0}^L p_k = 1$), we have $\|\Phi_\alpha\| = 1$ and $\sum_{N=0}^\infty N^s \|P_N \Phi_\alpha\|^2 < \infty$ for all $s \ge 0$. Since $b_j D_{R'}(\alpha) = D_{R'}(\alpha)(b_j + \alpha u(j))$ and vectors in distinct sectors $\mathcal{H}_{L, L}, \mathcal{H}_{L, L-1}, \mathcal{H}_{L, L-2}$ are mutually orthogonal:
- $\sum_N N \|P_N \Phi_\alpha\|^2 = \sum_j \|(b_j + \alpha u(j))\Psi_L\|^2 = L + \alpha^2$;
- $g \sum_j \|(b_j - b_{j+1})\Phi_\alpha\|^2 = g \sum_j \|(b_j - b_{j+1})\Psi_L\|^2 + g \alpha^2 \sum_{j=0}^{R'} (u(j+1) - u(j))^2 \le g \sum_j \|(b_j - b_{j+1})\Psi_L\|^2 + \alpha^2$;
- $\frac{1}{2}\sum_j \|b_j^2 \Phi_\alpha\|^2 = \frac{1}{2}\sum_j \|(b_j^2 + 2\alpha u(j) b_j + \alpha^2 u(j)^2)\Psi_L\|^2 = \langle \Psi_L, V_L \Psi_L \rangle + 2 \alpha^2 \sum_j u(j)^2 \langle n_j \rangle + \frac{\alpha^4}{2} \sum_j u(j)^4 \le \langle \Psi_L, V_L \Psi_L \rangle + 2\alpha^2 + \frac{\alpha^4}{R'}$.

Since $\bar\mu(g) + 2g \ge 0$ by (29), for every $\alpha \in [0, \sqrt{R'}]$ we obtain
$$\sum_{N=0}^\infty \langle P_N \Phi_\alpha, (H_L - \bar\mu N) P_N \Phi_\alpha \rangle - (E_{L,L} - \bar\mu L) \le \bigl(3 - (\bar\mu + 2g)\bigr)\alpha^2 + \frac{\alpha^4}{R'} \le 4 \alpha^2. \tag{69}$$

On the other hand, since the $|\xi_k\rangle_\perp$ are mutually orthogonal (distinct $\hat N_\perp$),
$$\sum_{N=0}^\infty |N - L|\, \|P_N \Phi_\alpha\|^2 = \sum_{k=0}^L p_k \sum_{n=0}^\infty |n - k|\, |\langle n | D(\alpha) | k \rangle|^2.$$
For fixed $k \ge 0$ and $\alpha \ge 1$, let $Z_k$ take value $n - k$ with probability $|\langle n | D(\alpha) | k \rangle|^2$. Setting $W := (a^\dagger + \alpha)(a + \alpha) - k = (\hat n_a - k) + \alpha(a^\dagger + a) + \alpha^2$, we have $(\hat n_a - k)^j D(\alpha)|k\rangle = D(\alpha) W^j |k\rangle$ for $j = 1, 2$. Since $W|k\rangle = \alpha\sqrt{k+1}|k+1\rangle + \alpha^2 |k\rangle + \alpha\sqrt{k}|k-1\rangle$, isometry gives $m_2 := \mathbb{E}[Z_k^2] = \|W|k\rangle\|^2 = \alpha^2(2k + 1) + \alpha^4$. Applying $W$ once more yields
$$\begin{aligned}
W^2 |k\rangle &= \alpha^2 \sqrt{(k+1)(k+2)}\, |k+2\rangle + \alpha(1 + 2\alpha^2)\sqrt{k+1}\, |k+1\rangle + \bigl(\alpha^2(2k+1) + \alpha^4\bigr)|k\rangle \\
&\quad + \alpha(2\alpha^2 - 1)\sqrt{k}\, |k-1\rangle + \alpha^2 \sqrt{k(k-1)}\, |k-2\rangle
\end{aligned}$$
(with terms having negative index vanishing identically), so
$$m_4 := \mathbb{E}[Z_k^4] = \|W^2 |k\rangle\|^2 = \alpha^8 + 12\alpha^6 k + 6\alpha^6 + 6\alpha^4 k^2 + 6\alpha^4 k + 7\alpha^4 + 2\alpha^2 k + \alpha^2.$$
Therefore, for all $\alpha \ge 1$ and $k \ge 0$,
$$4 m_2^2 - m_4 = 10\alpha^4 k^2 + 4\alpha^6 k + 2\alpha^2(5\alpha^2 - 1)k + \alpha^2\bigl(3\alpha^2(\alpha^4 - 1) + 2\alpha^4 - 1\bigr) > 0.$$
By Hölder's inequality, $m_2 = \mathbb{E}[|Z_k|^{2/3} |Z_k|^{4/3}] \le (\mathbb{E}[|Z_k|])^{2/3} m_4^{1/3}$, so $\mathbb{E}[|Z_k|] \ge m_2^{3/2} m_4^{-1/2} \ge \frac{1}{2}\sqrt{m_2} \ge \frac{\alpha}{\sqrt{2}}\sqrt{k}$.

Put $S_L := \langle \Psi_L, \sqrt{\hat n_a} \Psi_L \rangle = \sum_{k=0}^L p_k \sqrt{k}$ and $C_g := 4g + \frac{16g}{\Delta} \le \frac{20g}{\Delta}$ (since $\Delta \le 1$). Combining (30) and (69) gives, for every $\alpha \in [1, \sqrt{R'}]$,
$$\frac{\Delta}{4\sqrt{2}}\, \alpha S_L - C_g \le 4 \alpha^2.$$
Choose $\alpha := \frac{\Delta S_L}{32\sqrt{2}}$. Since $S_L \le \sqrt{\langle \hat n_a \rangle} \le \sqrt{R'}$ and $\Delta \le 1$, we have $\alpha < \sqrt{R'}$. If $\alpha < 1$, then $S_L < \frac{32\sqrt{2}}{\Delta}$. If $\alpha \ge 1$, then $\frac{\Delta^2 S_L^2}{512} = \frac{\Delta}{4\sqrt{2}}\alpha S_L - 4\alpha^2 \le C_g \le \frac{20g}{\Delta}$, so $S_L \le \frac{16\sqrt{2 C_g}}{\Delta} \le \frac{32\sqrt{10g}}{\Delta^{3/2}}$. In either case, $S_L \le \frac{32\sqrt{2}}{\Delta} + \frac{32\sqrt{10g}}{\Delta^{3/2}}$.

Finally, for all real $0 \le x \le y$, we have $x \le \sqrt{2 R'}\sqrt{x} + 2|y - R'|$ (if $x \le 2 R'$, $x \le \sqrt{2 R'}\sqrt{x}$; if $x > 2 R'$, $y - R' > y/2 \ge x/2$). Applying this to the commuting operators $0 \le \hat n_a \le N_{[1, R']}$ gives $M_{L, R'} = \langle \hat n_a \rangle \le 2\sqrt{2R}\, S_L + 2 \langle |N_{[1, R']} - R'| \rangle$. Taking $\limsup_{L\to\infty}$ and invoking (19) and (68) proves (20).

If $G_g^-(r) \ge c r^{-\eta}$ for all $r \ge r_0$ with $c > 0$ and $\eta < 1/2$, set $\eta_+ := \max(\eta, 0) \in [0, 1/2)$. For $R \ge 2 r_0$, $\limsup_{L\to\infty} \sum_{r=0}^R G_L(r) \ge \sum_{r=r_0}^R G_g^-(r) \ge \frac{c}{2} R^{1 - \eta_+}$, which contradicts (20) as $R \to \infty$ if $\Delta_c(g) > 0$; thus $\Delta_c(g) = 0$. If $g_c < \infty$ (note $g_c > 0$ by Theorem 1(a)) and $\eta(g_c)$ exists with $\eta(g_c) < 1/2$, setting $\eta' := \frac{1}{2}(\eta(g_c) + \frac{1}{2}) < 1/2$ gives $G_{g_c}^-(r) \ge r^{-\eta'}$ for all large $r$, so $\Delta_c(g_c) = 0$; by part (a) and $\Delta_c \ge 0$, $\lim_{g \to g_c} \Delta_c(g) = 0$. $\square$

**Remark 6.1 (Obstruction to applying [Lam21] directly to Theorem 4(b)).**
On $P_L$ at $N = L$, the integer-valued height function $h_j := \sum_{i=1}^j (n_i - 1)$ ($h_0 = h_L = 0$) satisfies $n_j = 1 + h_j - h_{j-1} \ge 0$, so its spatial gradient potential is asymmetric (forbidding $h_j - h_{j-1} \le -2$ while allowing arbitrarily large positive increments). Moreover, the bosonic hopping factors break the Holley (FKG) lattice condition for the imaginary-time height-function law. Already on $P_3$ at $N = 3$, let $K(h, h') := \langle h | e^{-\Delta t\, H_3^\circ(g)} | h' \rangle$ for $h = (h_1, h_2)$, and take $x = (0, 1)$, $x' = (1, 1)$, $y = (1, 0)$, $y' = (1, 0)$ (corresponding to occupations $(1, 2, 0)$, $(2, 1, 0)$, $(2, 0, 1)$, $(2, 0, 1)$), so $(x \vee y, x' \vee y') = ((1, 1), (1, 1))$ and $(x \wedge y, x' \wedge y') = ((0, 0), (1, 0))$ (occupations $(1, 1, 1)$ and $(2, 0, 1)$). As $\Delta t \downarrow 0$, $K(x, x') = 2g\,\Delta t + O(\Delta t^2)$, $K(x \wedge y, x' \wedge y') = \sqrt{2}\, g\,\Delta t + O(\Delta t^2)$, and the two diagonal entries are $1 + O(\Delta t)$, so for the two-slice periodic weight $P(h, h') = K(h, h') K(h', h)$,
$$\frac{P(x \vee y, x' \vee y')\, P(x \wedge y, x' \wedge y')}{P(x, x')\, P(y, y')} = \frac{1}{2} + O(\Delta t) < 1$$
for all sufficiently small $\Delta t > 0$ and every $g > 0$.

---

## 7. Proof of Theorem 5: Conditional Zero-Temperature McBryan–Spencer Bound

*Proof of Theorem 5.* First observe that for any $L \ge L_0$ and *any* $v \in \mathbb{R}^L$ with $\|v\|_2 \le \delta$, putting $\bar v := L^{-1}\sum_{j=1}^L v_j$ and $\tilde v_j := v_j - \bar v$ gives $\sum_j \tilde v_j = 0$, $\|\tilde v\|_2^2 = \|v\|_2^2 - L \bar v^2 \le \|v\|_2^2 \le \delta^2$, and $\sum_j v_j (n_j - 1) = \sum_j \tilde v_j (n_j - 1)$ on $\mathcal{H}_{L,L}$. Hence (21) implies
$$\lambda_{\min}\!\left(H_L(g)\big|_{\mathcal{H}_{L,L}} - \sum_{j=1}^L v_j n_j\right) \ge E_{L,L}(g) - \sum_{j=1}^L v_j - \frac{\chi_*}{2} \|v\|_2^2. \tag{70}$$

Set
$$s := \sqrt{\frac{2g}{\chi_*}}, \qquad c := \frac{1}{2\pi\sqrt{2g\chi_*}}, \qquad a := \max\!\left(2,\, c,\, \frac{24 c^2 s^2}{\delta^2},\, \left(\frac{8 g c^2}{\delta}\right)^{2/3}\right), \qquad \epsilon := \min\!\left(\frac{1}{2},\, \frac{\delta}{2(1 + 6g)}\right).$$
For $1 \le r < 8a$, $G_g^+(r) \le 1 \le (8a)^c r^{-c}$. Assume now $r \ge 8a \ge 16$, and fix $L \ge \max(L_0, 2r + 1)$. Put $R_0 := \frac{r - 2}{2} \ge \frac{r}{4} \ge 2a$, $T_0 := R_0 / s$, and $T := 1 + T_0$. For $x \ge 0$ and $\sigma \ge 0$, define
$$\phi(x, \sigma) := c \max\!\left(0,\, \ln\frac{R_0}{\sqrt{x^2 + s^2 \sigma^2 + a^2}}\right),$$
and for $j \in \mathbb{Z}/L\mathbb{Z}$ and $\sigma \in [0, T_0]$, set $\alpha_j(\sigma) := \phi(d_L(j, r), \sigma) - \phi(d_L(j, 0), \sigma)$. Note that $\phi(x, \sigma) = 0$ whenever $x^2 + s^2 \sigma^2 + a^2 \ge R_0^2$; in particular $\alpha_j(T_0) = 0$ for all $j$. Let $S_0 := \{j : d_L(j, 0) < R_0\}$ and $S_r := \{j : d_L(j, r) < R_0\}$. Since $L > 2r$, $d_L(0, r) = r$, so for any $j \in S_0$ and $k \in S_r$, $d_L(j, k) > r - 2 R_0 = 2$, i.e., $d_L(j, k) \ge 3$. Thus the $1$-neighborhoods of $S_0$ and $S_r$ are disjoint, and in particular $\alpha_0(0) - \alpha_r(0) = -2\phi(0, 0) = -2c \ln(R_0 / a)$. Also $R_0 + 1 = r/2 < L/4$, so the bonds touching $S_0$ are in bijection with $\{j \in \mathbb{Z} : \min(|j|, |j + 1|) < R_0\}$ with $d_L(j \bmod L, 0) = |j|$ and $d_L((j+1) \bmod L, 0) = |j + 1|$.

Define continuous, piecewise-$C^1$ profiles $\alpha^\pm : [0, T] \to \mathbb{R}^L$ (with finitely many corners, at $\tau = 1$ and where $d_L(j, 0)^2 + s^2(\tau - 1)^2 + a^2 = R_0^2$) by
$$\alpha_j^+(\tau) := \begin{cases} \alpha_j(0) + \epsilon(1 - \tau)\delta_{j, r} & \text{if } \tau \in [0, 1], \\ \alpha_j(\tau - 1) & \text{if } \tau \in [1, T], \end{cases} \qquad \alpha_j^-(\tau) := \begin{cases} -\alpha_j(0) + \epsilon(1 - \tau)\delta_{j, 0} & \text{if } \tau \in [0, 1], \\ -\alpha_j(\tau - 1) & \text{if } \tau \in [1, T]. \end{cases}$$
Let $U_\pm(\tau) := \exp\bigl(\sum_{j=1}^L \alpha_j^\pm(\tau) n_j\bigr)$ on $\mathcal{H}_{L,L}$ (self-adjoint and invertible, with $U_\pm(T) = I$). Since $e^{-\alpha_0(0) n_0} b_0^\dagger e^{\alpha_0(0) n_0} = e^{-\alpha_0(0)} b_0^\dagger$, $e^{-\alpha_r(0) n_r} b_r e^{\alpha_r(0) n_r} = e^{\alpha_r(0)} b_r$, and $\Psi_L = e^{T E_{L,L}} e^{-T H_L} \Psi_L$, we have the exact identity
$$G_L(r) = e^{\alpha_0(0) - \alpha_r(0)} e^{2 T E_{L,L}} \bigl\langle U_-(0) e^{-T H_L} \Psi_L,\, \bigl(e^{-\epsilon n_0} b_0^\dagger b_r e^{-\epsilon n_r}\bigr)\, U_+(0) e^{-T H_L} \Psi_L \bigr\rangle. \tag{71}$$
Since $0 \ne r$ and $\|b_r e^{-\epsilon n_r}\| = \|e^{-\epsilon n_0} b_0^\dagger\| \le \sup_{n \ge 1} \sqrt{n}\, e^{-\epsilon n} \le (2 e \epsilon)^{-1/2}$ (as $x e^{-x} \le e^{-1}$ for $x \ge 0$), we have $\|e^{-\epsilon n_0} b_0^\dagger b_r e^{-\epsilon n_r}\| \le (2 e \epsilon)^{-1}$.

For $t \in [0, T]$, set $w_\pm(t) := U_\pm(T - t) e^{-t H_L} \Psi_L$. Then $\|w_\pm(0)\| = 1$, $w_\pm(T) = U_\pm(0) e^{-T H_L} \Psi_L$, and $\|w_\pm(t)\| > 0$ for all $t \in [0, T]$. At every non-corner $t$, putting $\tau := T - t$,
$$w'_\pm(t) = -\left(\sum_{j=1}^L \dot\alpha_j^\pm(\tau) n_j + U_\pm(\tau) H_L U_\pm(\tau)^{-1}\right) w_\pm(t),$$
so $\frac{d}{dt} \|w_\pm(t)\|^2 = -2 \langle w_\pm(t), S_\pm(\tau) w_\pm(t) \rangle$, where the Hermitian part is (using $U_\pm b_j^\dagger b_{j+1} U_\pm^{-1} = e^{\alpha_j^\pm - \alpha_{j+1}^\pm} b_j^\dagger b_{j+1}$)
$$S_\pm(\tau) = H_L - g \sum_{j=1}^L \kappa_j^\pm(\tau) (b_j^\dagger b_{j+1} + b_{j+1}^\dagger b_j) + \sum_{j=1}^L \dot\alpha_j^\pm(\tau) n_j, \qquad \kappa_j^\pm(\tau) := \cosh\bigl(\alpha_j^\pm(\tau) - \alpha_{j+1}^\pm(\tau)\bigr) - 1 \ge 0.$$
Since $b_j^\dagger b_{j+1} + b_{j+1}^\dagger b_j \le n_j + n_{j+1}$, we have $S_\pm(\tau) \ge H_L - \sum_{j=1}^L v_j^\pm(\tau) n_j$, where
$$v_j^\pm(\tau) := -\dot\alpha_j^\pm(\tau) + q_j^\pm(\tau), \qquad q_j^\pm(\tau) := g\bigl(\kappa_j^\pm(\tau) + \kappa_{j-1}^\pm(\tau)\bigr).$$
Under the reflection $j \mapsto r - j \pmod L$, $\alpha_{r-j}^+(\tau) = \alpha_j^-(\tau)$, hence $\kappa_j^-(\tau) = \kappa_{r-j-1}^+(\tau)$ and $v_j^-(\tau) = v_{r-j}^+(\tau)$. Thus $\|v^-(\tau)\|_2 = \|v^+(\tau)\|_2$ and $\sum_j v_j^-(\tau) = \sum_j v_j^+(\tau)$.

We now verify $\|v^+(\tau)\|_2 \le \delta$ and bound the resulting integral. For $\sigma \in [0, T_0]$, put $b := \sqrt{s^2 \sigma^2 + a^2} \ge a \ge 2$ and $d_j(\sigma) := \phi(|j|, \sigma) - \phi(|j + 1|, \sigma)$ ($j \in \mathbb{Z}$). Wherever differentiable, $|\partial_x \phi(x, \sigma)| = \frac{c x}{x^2 + b^2} \mathbf{1}_{x^2 + b^2 < R_0^2} \le \frac{c}{2b} \le \frac{c}{2a} \le \frac{1}{2}$ and $|\partial_\sigma \phi(x, \sigma)| = \frac{c s^2 \sigma}{x^2 + b^2} \mathbf{1}_{x^2 + b^2 < R_0^2} \le \frac{c s b}{x^2 + b^2}$. Hence $|d_j(\sigma)| \le \frac{c}{2b} \le \frac{1}{2}$, and on all of $[0, T]$, $|\alpha_j^+(\tau) - \alpha_{j+1}^+(\tau)| \le \frac{c}{2a} + \epsilon \le 1$. For $|t| \le 1$,
$$\cosh t - 1 = \sum_{k=1}^\infty \frac{t^{2k}}{(2k)!} \le \frac{t^2}{2} + \frac{t^4}{24} \sum_{m=0}^\infty 30^{-m} = \frac{t^2}{2} + \frac{5}{116} t^4 \le \frac{t^2}{2} + \frac{t^4}{12} \le t^2.$$
By Cauchy–Schwarz on $[j, j + 1]$ and the substitution $x = b \tan\theta$,
$$\sum_{j \in \mathbb{Z}} d_j(\sigma)^2 \le \int_{-\infty}^\infty \bigl(\partial_x \phi(|x|, \sigma)\bigr)^2\, dx \le \int_{-\infty}^\infty \frac{c^2 x^2}{(x^2 + b^2)^2}\, dx = \frac{\pi c^2}{2 b}, \tag{72}$$
so $\sum_{j \in \mathbb{Z}} d_j(\sigma)^4 \le \frac{c^2}{4 b^2} \cdot \frac{\pi c^2}{2b} = \frac{\pi c^4}{8 b^3}$. Because $x \mapsto (\partial_\sigma \phi(x, \sigma))^2$ is nonincreasing on $[0, \infty)$ (for every non-corner $\sigma$),
$$\sum_{j \in \mathbb{Z}} \bigl(\partial_\sigma \phi(|j|, \sigma)\bigr)^2 \le \bigl(\partial_\sigma \phi(0, \sigma)\bigr)^2 + \int_{-\infty}^\infty \bigl(\partial_\sigma \phi(|x|, \sigma)\bigr)^2\, dx \le c^2 s^2 b^2 \left(\frac{1}{b^4} + \frac{\pi}{2 b^3}\right) \le \frac{3 c^2 s^2}{b} \tag{73}$$
(using $\int_{-\infty}^\infty (x^2 + b^2)^{-2}\, dx = \frac{\pi}{2 b^3}$ and $\frac{1}{b} + \frac{\pi}{2} \le \frac{1}{2} + \frac{\pi}{2} < 3$).

- *Main interval $\tau \in (1, T)$ ($\sigma = \tau - 1 \in (0, T_0)$, non-corner):* Write $\kappa(\sigma) := \kappa^+(\sigma + 1)$ and $q(\sigma) := q^+(\sigma + 1)$. By disjointness of the $1$-neighborhoods of $S_0$ and $S_r$, $\|\dot\alpha(\sigma)\|_2^2 = 2 \sum_{j \in \mathbb{Z}} (\partial_\sigma \phi(|j|, \sigma))^2 \le \frac{6 c^2 s^2}{b} \le \frac{6 c^2 s^2}{a} \le \frac{\delta^2}{4}$, and $\|q(\sigma)\|_2 \le 2g \|\kappa(\sigma)\|_2 \le 2g \bigl(2 \sum_{j \in \mathbb{Z}} d_j(\sigma)^4\bigr)^{1/2} \le \frac{\sqrt{\pi}\, g c^2}{b^{3/2}} \le \frac{2 g c^2}{b^{3/2}} \le \frac{2 g c^2}{a^{3/2}} \le \frac{\delta}{4}$. Thus $\|v^+(\tau)\|_2 \le \frac{3\delta}{4} < \delta$.
- *Buffer interval $\tau \in (0, 1)$:* Here $\|\dot\alpha^+(\tau)\|_2 = \epsilon$, and $\kappa_j^+(\tau)$ agrees with $\kappa_j(0)$ except at $j \in \{r - 1, r\}$, where $|\cosh t - \cosh t'| \le \sinh(1)|t - t'| \le 2\epsilon$ (for $|t|, |t'| \le 1$). Thus $\|\kappa^+(\tau) - \kappa(0)\|_2 \le 2\sqrt{2}\,\epsilon \le 3\epsilon$, so $\|q^+(\tau)\|_2 \le \|q(0)\|_2 + 6g\epsilon \le \frac{\delta}{4} + 6g\epsilon$ and $\|v^+(\tau)\|_2 \le \frac{\delta}{4} + (1 + 6g)\epsilon \le \frac{3\delta}{4} < \delta$.

Therefore (70) applies at every non-corner $\tau \in [0, T]$. Integrating $\frac{d}{dt} \ln \|w_\pm(t)\| \le -\lambda_{\min}(S_\pm(T - t))$ over $[0, T]$ (where $t \mapsto \ln \|w_\pm(t)\|$ is continuous and piecewise $C^1$) yields
$$e^{T E_{L,L}} \|w_\pm(T)\| \le \exp\!\left(\int_0^T \left(\sum_{j=1}^L v_j^+(\tau) + \frac{\chi_*}{2} \|v^+(\tau)\|_2^2\right) d\tau\right). \tag{74}$$
On $(0, 1)$, $\sum_j v_j^+(\tau) + \frac{\chi_*}{2}\|v^+(\tau)\|_2^2 \le \epsilon + 2g\bigl(\sum_j \kappa_j(0) + 4\epsilon\bigr) + \frac{\chi_* \delta^2}{2} \le (1 + 8g)\epsilon + \frac{2\pi g c^2}{a} + \frac{\chi_* \delta^2}{2} =: K_{\mathrm{buf}}$. On $(1, T)$, under $j \mapsto r - j$ we have $\dot\alpha_{r-j}(\sigma) = -\dot\alpha_j(\sigma)$ and $q_{r-j}(\sigma) = q_j(\sigma)$, so $\sum_j \dot\alpha_j(\sigma) = 0$ and $\langle \dot\alpha(\sigma), q(\sigma) \rangle = 0$. Hence, by (72) and (73),
$$\sum_{j=1}^L v_j^+(\sigma + 1) = 4g \sum_{j \in \mathbb{Z}} \bigl(\cosh d_j(\sigma) - 1\bigr) \le 2g \int_{-\infty}^\infty \bigl(\partial_x \phi(|x|, \sigma)\bigr)^2\, dx + \frac{\pi g c^4}{24 b^3},$$
$$\frac{\chi_*}{2} \|v^+(\sigma + 1)\|_2^2 = \frac{\chi_*}{2}\bigl(\|\dot\alpha(\sigma)\|_2^2 + \|q(\sigma)\|_2^2\bigr) \le \chi_* \int_{-\infty}^\infty \bigl(\partial_\sigma \phi(|x|, \sigma)\bigr)^2\, dx + \frac{\chi_* c^2 s^2}{b^2} + \frac{2 \chi_* g^2 c^4}{b^3}.$$
Integrating the remainder terms over $\sigma \in [0, T_0]$ (using $\int_0^\infty b^{-2}\, d\sigma = \frac{\pi}{2 s a}$ and $\int_0^\infty b^{-3}\, d\sigma = \frac{1}{s a^2}$) yields a constant $K_{\mathrm{rem}} := \frac{\pi \chi_* c^2 s}{2 a} + \frac{1}{s a^2}\bigl(\frac{\pi g c^4}{24} + 2 \chi_* g^2 c^4\bigr)$ independent of $r$ and $L$. For the leading integral, substitute $y = s \sigma$ ($d\sigma = dy/s$), use $\chi_* s^2 = 2g$, and pass to polar coordinates $(x, y) = (\rho\cos\theta, \rho\sin\theta)$ on $\theta \in (0, \pi)$, $0 < \rho < \sqrt{R_0^2 - a^2}$:
$$\begin{aligned}
\int_0^{T_0} \int_{-\infty}^\infty \Bigl(2g (\partial_x \phi)^2 + \chi_* (\partial_\sigma \phi)^2\Bigr) dx\, d\sigma &= \frac{2g c^2}{s} \iint_{\substack{y > 0 \\ x^2 + y^2 < R_0^2 - a^2}} \frac{x^2 + y^2}{(x^2 + y^2 + a^2)^2}\, dx\, dy \\
&\le \frac{2\pi g c^2}{s} \int_0^{\sqrt{R_0^2 - a^2}} \frac{\rho\, d\rho}{\rho^2 + a^2} = \frac{2\pi g c^2}{s} \ln\frac{R_0}{a}.
\end{aligned}$$
Substituting (74) (for both $w_+$ and $w_-$) into (71), and noting that $\frac{4\pi g}{s} = 2\pi\sqrt{2g\chi_*}$ so $-2c + \frac{4\pi g c^2}{s} = -2c + c = -c$, we obtain
$$G_L(r) \le \frac{e^{2(K_{\mathrm{buf}} + K_{\mathrm{rem}})}}{2 e \epsilon} \left(\frac{R_0}{a}\right)^{-c} \le \frac{e^{2(K_{\mathrm{buf}} + K_{\mathrm{rem}})}}{2 e \epsilon} (4a)^c\, r^{-c}.$$
Taking $\limsup_{L \to \infty}$ and setting $C := \max\!\bigl((8a)^c,\, \frac{(4a)^c}{2 e \epsilon} e^{2(K_{\mathrm{buf}} + K_{\mathrm{rem}})}\bigr)$ yields (22). $\square$

*Remark 7.1.* Proving (21) unconditionally for the Bose–Hubbard model remains open. Note that (21) is equivalent to a uniform local quadratic lower bound on the static density-response energy (for instance, in the gapped Mott phase one expects it from a uniform spectral gap and local compressibility, while at weak coupling $\chi_*$ is expected to approach $1 + O(g^{-1/2})$ from above, matching the Bogoliubov exponent $(2\pi\sqrt{2g})^{-1}$). Neither a uniform Hubbard–Stratonovich diamagnetic inequality (whose $N$-particle trace, with purely imaginary coupling $i \theta_j n_j$ to a real Gaussian auxiliary field, lacks positivity for repulsive $U > 0$) nor naive site reflection positivity gives (21) directly.

---

## References

All entries below were opened and inspected in the cited arXiv versions and are referenced strictly for context; no external theorem from these works is invoked in the proofs above.

- **[BP99]** O. Bolina and J. R. Parreira, "Bounds on Correlation Functions of Quantum Rotators", arXiv:math-ph/9905004v1 (6 May 1999).
- **[DFPR20]** S. Del Vecchio, J. Fröhlich, A. Pizzo, and S. Rossi, "Lie-Schwinger block-diagonalization and gapped quantum chains with unbounded interactions", arXiv:1908.07450v2 (11 Feb 2020).
- **[DL26]** T. Durand and P. Lammers, "The BKT transition and surface tension differentiability", arXiv:2605.28473v1 (27 May 2026), unrefereed preprint.
- **[EFG11]** S. Ejima, H. Fehske, and F. Gebhard, "Dynamic properties of the one-dimensional Bose–Hubbard model", arXiv:1102.2028v1 (10 Feb 2011).
- **[FFU06]** R. Fernández, J. Fröhlich, and D. Ueltschi, "Mott transition in lattice boson models", arXiv:math-ph/0509060v2 (19 Jan 2006).
- **[Gro26]** T. Grover, "Rigorous lower bound on the Mott gap in the Hubbard model on arbitrary graphs", arXiv:2612.19847v1 (12 Dec 2026), unrefereed preprint.
- **[Kom05]** T. Koma, "Spectral Gap and Decay of Correlations in U(1)-Symmetric Lattice Systems in Dimensions $D < 2$", arXiv:math-ph/0505022v3 (23 Nov 2005).
- **[Lam21]** P. Lammers, "Height function delocalisation on cubic planar graphs", arXiv:2012.09687v3 (20 Oct 2021).
- **[MNW26]** N. Mokrzański, M. Napiórkowski, and J. Wojtkiewicz, "Ground state energy of the dilute Bose-Hubbard gas on Bravais lattices", arXiv:2602.16566v3 (25 Aug 2026), unrefereed preprint.
- **[SPW20]** P. Stachura, W. Pusz, and J. Wojtkiewicz, "Non-existence of Bose-Einstein condensation in Bose-Hubbard model in dimensions 1 and 2", arXiv:1908.09188v2 (26 Mar 2020).
- **[TW21]** H. Tasaki and H. Watanabe, "Off-Diagonal Long-Range Order Implies Vanishing Charge Gap", arXiv:2105.10692v3 (22 Oct 2021).
