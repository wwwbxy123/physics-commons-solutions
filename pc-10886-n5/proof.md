# Certified Mixed-Correlator 3D Ising Island of Width Below $10^{-3}$ Without a Spin-2 Gap

**Problem:** Physics Commons `PC-10886` (*Exact leading operator data of the three-dimensional Ising conformal theory*), 3D Ising collection, **block N5** (*Narrower islands*, first rung: certified $\Delta_\sigma$ width below $10^{-3}$).

---

## 1. Main Results, Scope, and Prior-Art Comparison

### 1.1. Statement of the main results

Throughout this proof, a *unitary three-dimensional Euclidean conformal field theory (CFT)* means a theory obeying the standard radial-quantization, conformal-covariance, and crossing-symmetry axioms (C1)–(C4) stated explicitly in Section 2.1 (with a unique vacuum at $\Delta = 0$ and a countable primary spectrum). A non-identity scalar primary is called *relevant* if its scaling dimension satisfies $0 < \Delta < 3$.

We prove a computer-assisted, continuous-region enclosure of $(\Delta_\sigma, \Delta_\varepsilon)$ from the coupled four-point functions of $\sigma$ and $\varepsilon$ using the true untruncated three-dimensional conformal blocks, all spins (both even and odd), and exact/ball-arithmetic $2 \times 2$ positive-definiteness certificates. Define the closed initial window and open target rectangle
$$
W := \left[\frac{1}{2},\, \frac{1081}{2000}\right] = [0.5,\, 0.5405],
\qquad
R_{\mathrm{inner}} := \left(\frac{5179}{10000},\, \frac{2593}{5000}\right) \times \left(\frac{1409}{1000},\, \frac{2831}{2000}\right) = (0.5179,\, 0.5186) \times (1.409,\, 1.4155).
$$

**Theorem 1 (Certified mixed-correlator enclosure without a spin-2 gap).**
*Let $\mathcal{T}$ be a unitary three-dimensional Euclidean CFT satisfying axioms (C1)–(C4) of Section 2.1 together with:*
- *(A1) ($\mathbb{Z}_2$ symmetry) $\mathcal{T}$ admits a unitary $\mathbb{Z}_2$ global symmetry commuting with the conformal group, fixing the vacuum, and compatible with the reality involution on local operators.*
- *(A2) (Single relevant $\mathbb{Z}_2$-odd scalar in $W$) Up to nonzero scalar multiple, $\mathcal{T}$ contains a unique relevant $\mathbb{Z}_2$-odd scalar primary $\sigma$ (so every other $\mathbb{Z}_2$-odd scalar primary satisfies $\Delta \ge 3$), and its scaling dimension lies in the initial window $\Delta_\sigma \in W = [1/2, 1081/2000]$.*
- *(A3) (At most one relevant $\mathbb{Z}_2$-even scalar) Up to nonzero scalar multiple, $\mathcal{T}$ contains at most one non-identity relevant $\mathbb{Z}_2$-even scalar primary (so if one exists, every other non-identity $\mathbb{Z}_2$-even scalar primary satisfies $\Delta \ge 3$).*

*In particular, no spin-2 gap, no existence or uniqueness of a conserved stress tensor, no stress-tensor Ward identity, no lower bound $\Delta_\varepsilon \ge 2\Delta_\sigma$, and no four-point-function upper bound (such as Lebowitz or one-bubble inequalities) is assumed. Then:*
1. *$\mathcal{T}$ contains a unique (up to nonzero scalar multiple) non-identity relevant $\mathbb{Z}_2$-even scalar primary $\varepsilon$. Choosing $\sigma$ and $\varepsilon$ to be real (Hermitian) and unit-normalized, $\langle \sigma(x)\sigma(y)\rangle = \lvert x - y\rvert^{-2\Delta_\sigma}$ and $\langle \varepsilon(x)\varepsilon(y)\rangle = \lvert x - y\rvert^{-2\Delta_\varepsilon}$, the three-point OPE coefficient $\lambda_{\sigma\sigma\varepsilon}$ is real and nonzero (so the sign of $\varepsilon$ may be fixed uniquely by $\lambda_{\sigma\sigma\varepsilon} > 0$).*
2. *The scaling dimensions satisfy*
   $$
   (\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{inner}} = \left(\frac{5179}{10000},\, \frac{2593}{5000}\right) \times \left(\frac{1409}{1000},\, \frac{2831}{2000}\right) = (0.5179,\, 0.5186) \times (1.409,\, 1.4155).
   $$
   *In particular, the certified $\Delta_\sigma$ width is $7/10000 = 0.0007 < 10^{-3}$ (with $\Delta_\varepsilon$ width $13/2000 = 0.0065$ and area $91/20000000 = 4.55 \times 10^{-6}$), and the free-scalar unitarity-bound endpoints $\Delta_\sigma = 1/2$ and $\Delta_\varepsilon = 1/2$, as well as all four closed boundary edges of $R_{\mathrm{inner}}$, are excluded.*

*Remark 1.1 (Spatial parity).* Spatial parity invariance is not required in Theorem 1 when (A2) and (A3) count all $\mathbb{Z}_2$-odd and $\mathbb{Z}_2$-even scalar primaries. If $\mathcal{T}$ is additionally invariant under spatial parity $\mathcal{P}: x \mapsto -x$ commuting with $\mathbb{Z}_2$ and compatible with the reality involution on scalar primaries (as in the statement of `PC-10886`), and $\sigma$ has parity eigenvalue $p_\sigma \in \{+1, -1\}$, then (A2) and (A3) may be weakened to restrict only $\mathbb{Z}_2$-odd scalar primaries of parity $p_\sigma$ and non-identity $\mathbb{Z}_2$-even scalar primaries of parity $+1$ (Section 2.2); the forced operator $\varepsilon$ in part (1) is then automatically parity-even and unique (up to nonzero scalar multiple) among parity-even non-identity relevant $\mathbb{Z}_2$-even scalar primaries (with the orthogonal primary decomposition of (C2) chosen in joint $(\mathbb{Z}_2, \mathcal{P})$-eigenmultiplets).

*Remark 1.2 (Role of the initial window and the endpoint $\Delta_\sigma = 1/2$).* By Lemma 4, every non-identity scalar primary in a unitary 3D CFT satisfies $\Delta_\sigma \ge 1/2$, so $\Delta_\sigma \in [1/2, 1081/2000]$ is equivalent to the single one-sided upper bound $\Delta_\sigma \le 1081/2000$. Unlike single-correlator $\langle \sigma\sigma\sigma\sigma\rangle$ analyses, the endpoint $\Delta_\sigma = 1/2$ is excluded here directly by combining the single-correlator $\langle \sigma\sigma\sigma\sigma\rangle$ gap certificate on $[1/2, 25001/50000]$ with Proposition 2 applied to $\langle \varepsilon\varepsilon\varepsilon\varepsilon\rangle$, with no appeal to a free-field theorem. In the 3D free massless scalar theory, $\sigma = \phi$ has $\Delta_\sigma = 1/2$ and $\varepsilon = {:}\phi^2{:}/\sqrt{2}$ has $\Delta_\varepsilon = 1 < 101/100$, which is consistent with Theorem 1 because ${:}\phi^4{:}$ is a second relevant $\mathbb{Z}_2$-even scalar at $\Delta = 2 < 3$, violating (A3). Note that Theorem 1 does *not* exclude $\Delta_\sigma > 1081/2000$ (for example, the bulk allowed region at larger $\Delta_\sigma$ in [KPS14, Fig. 2], p. 25, plotted at $n_{\max} = 6$ under $\Delta_{\sigma'} \ge 3$).

The lower-strip exclusion of $\Delta_\varepsilon \in [1/2, 101/100]$ uses only the single correlator $\langle \varepsilon\varepsilon\varepsilon\varepsilon\rangle$ and therefore holds as a standalone statement with no $\mathbb{Z}_2$ symmetry assumption.

**Proposition 2 (Standalone single-correlator lower bound on a unique relevant scalar).**
*Let $\mathcal{T}$ be a unitary three-dimensional Euclidean CFT satisfying axioms (C1)–(C4), and let $\varepsilon$ be a real (Hermitian) non-identity scalar primary of scaling dimension $\Delta_\varepsilon$ such that every non-identity scalar primary appearing with nonzero OPE coefficient in $\varepsilon \times \varepsilon$ either has dimension $\Delta = \Delta_\varepsilon$ or satisfies $\Delta \ge 3$. Then*
$$
\Delta_\varepsilon > \frac{101}{100} = 1.01.
$$
*In particular, $\Delta_\varepsilon = 1/2$ is excluded (even if degenerate scalars of dimension $1/2$ are present, since every scalar primary of dimension $1/2$ decouples from $\varepsilon \times \varepsilon$ by Lemma 5).*

*Remark 1.3 (Consistency of Proposition 2 with generalized free fields).* For a 3D generalized free scalar $\phi$ of dimension $\Delta_\phi = 1/2$, $\varepsilon = {:}\phi^2{:}/\sqrt{2}$ has $\Delta_\varepsilon = 1$, and $\varepsilon \times \varepsilon$ contains ${:}\phi^4{:}$ at $\Delta = 2 < 3$. The bound $101/100$ is not claimed to be numerically sharp; it is chosen as a clean rational threshold strictly above $1$ that removes the entire strip $\Delta_\varepsilon \in [1/2, 101/100]$ (including the diagonal $\Delta_\varepsilon = \Delta_\sigma$ and the scalar pole $\Delta_\varepsilon = 1/2$) at derivative orders $\Lambda \in \{11, 15\}$.

**Corollary 3 (Conditional critical-exponent enclosure).**
*Assume that the scaling limit of the critical three-dimensional ferromagnetic Ising universality class is described by a CFT $\mathcal{T}$ satisfying the hypotheses of Theorem 1 (with $\Delta_\sigma \in [1/2, 1081/2000]$), with the standard scaling-exponent dictionary $\eta = 2\Delta_\sigma - 1$ and $\nu = 1/(3 - \Delta_\varepsilon)$. Then*
$$
\eta \in \left(\frac{179}{5000},\, \frac{93}{2500}\right) = (0.0358,\, 0.0372),
\qquad
\nu \in \left(\frac{1000}{1591},\, \frac{2000}{3169}\right) \subset (0.62853,\, 0.63112).
$$

### 1.2. Scope, conditional status, and what remains open

- **Relation to `PC-10886` (partial result).** Problem `PC-10886` asks whether the four leading scalar CFT data $(\Delta_\sigma, \Delta_\varepsilon, \lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon})$ of the 3D Ising CFT can be determined *exactly* in closed form or as the unique solution of an explicit finite or integrable analytic system. That overarching question remains open, and this work does not bound $\lambda_{\sigma\sigma\varepsilon}$ or $\lambda_{\varepsilon\varepsilon\varepsilon}$ (other than proving $\lambda_{\sigma\sigma\varepsilon} \neq 0$). Rather, Theorem 1 achieves the first rung of 3D Ising collection **block N5** (certified $\Delta_\sigma$ width below $10^{-3}$, here $7/10000 = 0.0007$) on the initial window $\Delta_\sigma \in [1/2, 1081/2000]$, self-containedly and without a spin-2 gap or stress-tensor assumption. The tighter block N5 rungs ($\Delta_\sigma$ width below $10^{-4}$ and $10^{-5}$), exclusion of $\Delta_\sigma > 1081/2000$, and quantitative bounds on $\lambda_{\sigma\sigma\varepsilon}$ and $\lambda_{\varepsilon\varepsilon\varepsilon}$ remain open.
- **Conditional status for the lattice model and existence/uniqueness.** Theorem 1 is a theorem about the class of CFTs obeying (C1)–(C4) and (A1)–(A3); it does not prove that the critical lattice 3D Ising model has a conformally invariant scaling limit obeying these axioms, nor that $\Delta_\sigma \le 1081/2000$ holds for that limit, nor that a CFT in $R_{\mathrm{inner}}$ exists or is unique. Thus Corollary 3 is strictly conditional on that identification.
- **No external unrefereed-preprint premises.** Only peer-reviewed published results are used as external mathematical inputs—specifically, the quadratic and quartic conformal Casimir PDEs and eigenvalues in [DO04, Eq. (1.5) and Sec. 2, Eqs. (2.1)–(2.4)] and [HOR13, Sec. 2, Eqs. (2.3)–(2.7)] (opened via their latest arXiv versions, `hep-th/0309180v2` and `arXiv:1305.1321v3`, with zero Crossref updates/errata). Every unrefereed preprint cited below ([Ree26], [CP26], [Wan26], [CDE+26], [Shm26a], [Shm26b], [Shm26c], [Xu26]) and prior accepted Commons submissions ([PC6652], [PC4312]) are cited solely for attribution and comparison and are never used as premises.
- **Numerical precision vs. rigor.** Our enclosure $R_{\mathrm{inner}}$ is much wider than the non-certified high-precision numerical bootstrap determinations—most notably $\Delta_\sigma = 0.5181489(10)$, $\Delta_\varepsilon = 1.412625(10)$ in [KPSV16, Abstract], $\Delta_\sigma = 0.518148806(24)$, $\Delta_\varepsilon = 1.41262528(29)$ at $\Lambda = 43$ in [CDE+25, Table 1], and $\Delta_\sigma = 0.5181488023(33)$, $\Delta_\varepsilon = 1.412625255(40)$ at $\Lambda = 51$ (under the aggressive gap assumptions of [CDE+26, Table 3], with non-rigorous uncertainties) in [CDE+26, Table 1]—because those studies evaluate truncated rational-block approximations over finite spin sets at discrete points in floating-point arithmetic, whereas Theorem 1 certifies a continuous region for the true untruncated blocks and all spins in exact and ball arithmetic.
- **Comparison with prior certified enclosures and nearby works.**
  - *Reehorst [Ree26] (unrefereed, `arXiv:2610.20701v1`, Sec. 2 and Sec. 8, Theorem 2, Eqs. (8.3)–(8.4)):* Using $\langle \sigma\sigma\sigma\sigma\rangle$ alone, assuming (a)–(d) of [Ree26, Sec. 2]—which include a conserved stress tensor at $\Delta = 3$ and the spin-2 gap $\Delta_{T'} \ge 11/2$—and the initial window $\Delta_\sigma \in [0.505, 0.5405]$, certifies $(\Delta_\sigma, \Delta_\varepsilon) \in (0.5055, 0.540) \times (1.23, 1.55)$ (area $0.0345 \times 0.32 = 0.01104 = 69/6250$, $\eta \in (0.011, 0.080)$, $\nu \in (100/177, 20/29)$). Section 10 of [Ree26] (Lemmas 11–13) develops analytic inputs (an 8-term recurrence and geometric coefficient bounds with 280 Bernstein certificates in the companion archive `10.5281/zenodo.21708207`, whose `README.md` was inspected; certificate `.zip` archives were not opened) for the mixed $\sigma$–$\varepsilon$ system without constructing mixed-correlator tile certificates. Theorem 1 drops both the stress-tensor assumption (c) and the spin-2 gap (d), extends the left endpoint of the initial window from $0.505$ down to the unitarity bound $1/2$ (inclusive), and shrinks the rectangle area from $69/6250$ to $91/20000000 = 4.55 \times 10^{-6}$ (a factor of $220800/91 \approx 2426.37$ smaller; $345/7 \approx 49.29\times$ narrower in $\Delta_\sigma$ and $640/13 \approx 49.23\times$ narrower in $\Delta_\varepsilon$).
  - *Accepted Commons submission `#6652` [PC6652] (block N2, Bo Chen, 2026-12-24; accepted proof text inspected, companion code files not opened):* Under the same single-correlator assumptions including a stress tensor and $\Delta_{T'} \ge 11/2$, widens the initial window to $[0.5005, 1.1]$ and certifies $(0.5095, 0.5260) \times (1.26, 1.48)$ (area $0.0165 \times 0.22 = 0.00363 = 363/100000$), and proves the cleared scalar-strip bound $0 < (2\tau - 1) b_s(\tau, 0) \le 1$ on $\tau \in (1/2, 1]$ for the unstripped equal-external diagonal radial coefficients [PC6652, Sec. 3.2, Theorem B]. Compared with [PC6652], Theorem 1 has a narrower right endpoint ($0.5405$ vs. $1.1$), closes the left strip $[1/2, 0.5005)$, drops both the stress-tensor and $\Delta_{T'} \ge 11/2$ assumptions, and achieves an area smaller by a factor of $72600/91 \approx 797.80$ ($165/7 \approx 23.57\times$ narrower in $\Delta_\sigma$, $440/13 \approx 33.85\times$ narrower in $\Delta_\varepsilon$).
  - *Accepted Commons submission `#4312` [PC4312] (block N6, Xiao Huang, 2026-12-22; accepted proof text inspected, companion code files not opened):* Certifies single-correlator bounds on $\lambda_{\sigma\sigma\varepsilon}$ and proves a uniform linear bound $1 \le b_s(\Delta, \ell) \le 1 + s/2$ on equal-external diagonal radial coefficients for $\tau \ge 1$ [PC4312, Sec. 3, Theorem 1(a)]. We do not use [PC4312] or [PC6652] as premises, and our `verify.py` is written independently of [PC4312] and [PC6652] (neither submission's code was opened); note that our $v_{2m}$ strips $(1 - r^2)^{-1}$ (so $v_{2m} = b_m - b_{m-1}$ at $\delta = 0$), giving $0 \le v_{2m} \le 1$ and $0 \le (2\Delta - 1) v_{2m} \le 1$ directly from the ${}_4F_3$ ratio.
  - *Wang [Wan26], Shmalo [Shm26a], [Shm26b], [Shm26c], and Xu [Xu26] (all unrefereed December 2026 Zenodo preprints):* [Wan26, Theorem 1] certifies a coupled non-identity scalar of dimension $< 147/100$ for a real scalar of dimension in $[5181/10000, 2591/5000] = [0.5181, 0.5182]$ without a spin-2 gap (using single-correlator radial polynomial rows via $P_j(1 + w)$ in [Wan26, Sec. 2.1]), and [Wan26, Theorem 2] gives a separate seventh-order mixed-crossing bound $\lvert \lambda_{\varepsilon\varepsilon\varepsilon}\rvert > 33/20$ on $[101/200, 203/400] \times [353/250, 1413/1000]$ assuming $\varepsilon$ is the only relevant non-identity even scalar primary in either identical OPE and without assuming uniqueness of relevant $\mathbb{Z}_2$-odd scalars (noting on p. 2 that the two results cannot be intersected to claim an isolated Ising spectrum). For single-correlator $\langle \sigma\sigma\sigma\sigma\rangle$, [Shm26a, Theorem 1] certifies a scalar below $6/5$ for $\Delta_\sigma \in [1/2, 101/200]$ and below $3/2$ for $\Delta_\sigma \in [101/200, 1059/2000]$ without a spin-2 gap. [Shm26b, Theorem 1.2 and Corollaries 1.3–1.4] assumes $\Delta_\varepsilon \ge 2\Delta_\sigma$ and no spin-2 gap, excluding $[x_c(\Delta_\sigma), 1.23]$ on $(1/2, 0.5295]$ (with $x_c$ rising from $1.0262$ to $1.0975$), excluding $[2\Delta_\sigma, 1.23]$ and obtaining $\Delta_\sigma > 0.510125$ under an additional upper bound on $G(1/2)$, and obtaining $\Delta_\sigma > 0.510125$ under [Ree26]'s spin-2-gap hypotheses (Corollary 1.4, leaving $(0.510125, 0.540) \times (1.23, 1.55)$ of area $239/25000 = 0.00956$, which is $191200/91 \approx 2101.10\times$ larger than $R_{\mathrm{inner}}$, with $1195/28 \approx 42.68\times$ wider $\Delta_\sigma$ and $640/13 \approx 49.23\times$ wider $\Delta_\varepsilon$). [Shm26c, Theorem 1.2(a)] proves single-correlator upper bounds on the lowest even scalar without a spin-2 gap (including $< 1.44$ for $\Delta_\sigma \le 0.5225$, $< 1.485$ for $\Delta_\sigma \le 0.5405$, and $< 1.4999$ for $\Delta_\sigma \le 0.545625$), and [Shm26c, Theorem 1.2(b)–(d)] proves $\eta > 1/400$ (part (b)), $\eta > 0.033$ ($\Delta_\sigma > 0.5165$, part (c), under at most one relevant scalar), and $1.25 < \Delta_\varepsilon < 1.485$ for $\Delta_\sigma \le 0.5405$ as well as $1.30 < \Delta_\varepsilon < 1.46$ for $\Delta_\sigma \le 0.5295$ (part (d)), all conditional on additional inputs (its assumptions (A4) $\Delta \ge 2\Delta_\sigma$ for every non-identity scalar in $\sigma \times \sigma$ and (A5) $G(1/2, 1/2) \le 2.27204$, plus (A6) at most one scalar dimension below $3$ in parts (c)–(d); for a conformally covariant critical Ising scaling limit, [Shm26c, Theorem 1.4] derives (A5) for $1/2 < \Delta_\sigma \le 0.5425$ from a spherical one-bubble inequality, and [Shm26c] also invokes Lebowitz's inequality for the lattice-Ising interpretation). [Xu26, Theorem 1.1] certifies a scalar below $3/2$ for $1 \le 2\Delta_\sigma \le 1.093$ ($\Delta_\sigma \le 0.5465$) using positive radial expansions. Note that [Shm26c] and [Xu26] reach slightly larger $\Delta_\sigma$ for the *one-sided* upper bound $\Delta_\varepsilon < 3/2$ (and [Shm26c, Theorem 1.2(a)] gives a slightly tighter upper bound $1.485$ at $\Delta_\sigma = 0.5405$ than our auxiliary $\langle \sigma\sigma\sigma\sigma\rangle$ tile at $299/200 = 1.495$), whereas none of these works isolates a closed two-sided $(\Delta_\sigma, \Delta_\varepsilon)$ island without a spin-2 gap or without extra $G(1/2)$ assumptions; on $W$, Theorem 1 yields $\Delta_\sigma \in (0.5179, 0.5186)$ (so $\Delta_\sigma > 0.5165$) and $\Delta_\varepsilon \in (1.409, 1.4155)$ (so $\Delta_\varepsilon < 1.44$).
  - *Other bootstrap frameworks and metadata-only check:* [KPS14, Sec. 3 and Sec. 5, Figs. 3–5] introduced the mixed-correlator $(\sigma, \varepsilon)$ 3D Ising island numerically (at $n_{\max} = 6$, i.e. $\Lambda = 11$, and $n_{\max} = 10$, $\Lambda = 19$). [GZ24, Sec. 3.5 and Sec. 4] combines analytic product functionals with outer approximation (cutting-plane LP) for single-correlator bounds. [CP26, Sec. 2, Sec. 4, and Sec. 6] formulates a block-free reflection-positive Gram-matrix SDP for single correlators in finite precision and leaves mixed correlators to future work. For completeness, a literature search also located a published article by Seer Kai [Kai26] (*Eur. Phys. J. B* 99, 8, January 2026, DOI `10.1140/epjb/s10051-025-01109-8`, zero Crossref updates), whose full text was not opened (metadata and zero updates checked via Crossref); as indicated by its title, it concerns harmonized bootstrap series and interval Monte Carlo. Because its full text was not opened, we do not audit or rely on [Kai26], and we frame Theorem 1 strictly as a self-contained, purely CFT-axiomatic certified mixed-correlator enclosure (avoiding unqualified priority claims over [Kai26]).
  - *No Lean formalization.* The computer-assisted part is certified by the standalone Python script `verify.py` using `fractions.Fraction` and `python-flint` (`fmpq_mpoly_ctx`, `arb`, `arb_mat`, `arb_poly`); it is not formalized in Lean or another proof assistant. The trusted computing base is documented in Section 6.6.

### 1.3. Per-statement prior-art classification table

Every numbered theorem, proposition, lemma, and corollary in this document is listed below in 1-to-1 correspondence with a single classification label.

| Statement | Classification | Closest prior work (exact locator) | Relation / increment |
|---|---|---|---|
| Theorem 1 | `new` | [KPS14, Sec. 5, Figs. 3–5]; [Ree26, Sec. 8, Thm. 2, Eq. (8.3), and Sec. 10]; [PC6652]; [Wan26, Thms. 1–2]; [Shm26b, Thm. 1.2, Cor. 1.3–1.4]; [Shm26c, Thm. 1.2] | Numerical island known from [KPS14], [KPSV16], [CDE+25]; here we give a rigorous continuous-region, untruncated-block, all-spin mixed-correlator proof on $[1/2, 1081/2000]$ of $\Delta_\sigma$ width $7/10000 < 10^{-3}$, dropping $\Delta_{T'} \ge 11/2$ and the stress tensor. |
| Proposition 2 | `new` | [Shm26a, Thm. 1]; [Shm26b, Thm. 1.2]; [Ree26, App. F, Lemma 14] | Certified continuous-interval $\langle \varepsilon\varepsilon\varepsilon\varepsilon\rangle$ bound $\Delta_\varepsilon > 101/100$ (including $\Delta_\varepsilon = 1/2$) when $\varepsilon$ is the only relevant non-identity scalar in $\varepsilon \times \varepsilon$; not numerically optimal. |
| Corollary 3 | `new` | [Ree26, Sec. 2, Eq. (2.4), and Sec. 8, Thm. 2(iii), Eq. (8.4)]; [Shm26c, Thm. 1.2(b)–(d)]; [CDE+25, Tables 1–2] | Immediate conditional translation of Theorem 1 via $\eta = 2\Delta_\sigma - 1$ and $\nu = 1/(3 - \Delta_\varepsilon)$; narrower than [Ree26] and [PC6652], wider than non-certified [CDE+25]. |
| Lemma 4 | `independent re-derivation / rigorous certification of known result` | [PRER12, Sec. 1, after Eq. (1.7)]; [HR13, Sec. 2.3, Eq. (2.31)] | Self-contained $\mathfrak{so}(4, 1)$ proof of 3D scalar ($\Delta \ge 1/2$) and spin-$\ell$ ($\Delta \ge \ell + 1$) unitarity bounds and exact null-state norms at saturation. |
| Lemma 5 | `independent re-derivation / rigorous certification of known result` | [Ree26, App. F, Lemma 14, p. 91] (unrefereed, non-premise) | Self-contained Laplacian proof that $\Delta_\varepsilon = 1/2$ forces $\lambda_{\phi\phi\varepsilon} = 0$ for any scalar primary $\phi$ (applied to $\phi = \sigma$ and $\phi = \varepsilon$). |
| Lemma 6 | `independent re-derivation / rigorous certification of known result` | [HR13, Sec. 2.3]; [KPS14, Sec. 4, Table 1 and Eq. (4.7)]; [Ree26, Sec. 10, p. 76, and App. F, p. 93] (unrefereed, non-premise) | Self-contained Todorov-operator proof in $d = 3$ that $\Delta_J = \ell + 1$ ($\ell \ge 1$) and $\Delta_\sigma \neq \Delta_\varepsilon$ force $\lambda_{J\sigma\varepsilon} = 0$. |
| Lemma 7 | `generalization/refinement` | [HR13, Sec. 3, Eqs. (3.1)–(3.3), fn. 13–14] | Explicit radial-quantization proof of $B_{k,j} \ge 0$ for $\tilde{g}_{\Delta,\ell}^{(\delta)} = v^{\delta/2} g_{\Delta,\ell}^{-\delta,\delta}$, parity-free $j \equiv \ell + k \pmod 2$, $\tilde{g}(r, -\eta) = (-1)^\ell g^{\delta,\delta}$, and real PSD $2 \times 2$ coupling matrix $L_{\mathcal{O}}$. |
| Lemma 8 | `independent re-derivation / rigorous certification of known result` | [PRER12, Sec. 2, Sec. 4–5]; [HR13, Sec. 3]; [Shm26b, Lemma 2.3] (unrefereed, non-premise) | Self-contained independent-variable $(z, \bar{z})$ polydisc convergence and term-by-term differentiation proof via the positive Fourier expansion of $P_j(\cos\theta)$ and the totally real slice $\bar{z} = z^*$. |
| Proposition 9 | `independent re-derivation / rigorous certification of known result` | [KPS14, Sec. 3.1–3.2, Eqs. (3.7)–(3.11)] | Re-derives the five mixed crossing equations in [HOR13] normalization with unified leg factor $(4v)^{\bar{\Delta}}$ via $v^{\Delta_\sigma} g^{-\delta,\delta} = v^{\bar{\Delta}} \tilde{g}^{(\delta)}$ and verifies $p_\sigma = \lambda_{\sigma\sigma\varepsilon}^2$. |
| Lemma 10 | `generalization/refinement` | [HR13, Sec. 3, Eq. (3.2)]; [Wan26, Sec. 2.1]; [Shm26a, Sec. 3.2, Lemma 4, and Sec. 4, Prop. 5(3)]; [Shm26b, Lemma 3.1, Prop. 3.2, Lemma 4.1, Sec. 5.2] (last three unrefereed, non-premise) | Single-correlator radial polynomial maps via $P_j$ about $1$ appear in [Wan26] and [Shm26a], and $(s, \xi)$ averaging with $(\omega, \tau) = (X_0/E, J/E^2)$ in [Shm26b]; here extended in radial $(r, \eta)$ coordinates to the full 5-equation mixed system ($2 \times 2$ PSD $\mathcal{T}_+$ and $T_{W_-^\pm, X_0}$) for $E \ge X_0$. |
| Lemma 11 | `generalization/refinement` | [HOR13, Sec. 2, Eqs. (2.3)–(2.7), (2.13a), (2.14), (2.16)]; [RY16, Sec. 3, Eqs. (3.7)–(3.10)] | Exact derivation of $D_z^{(4,3)}$ at $d = 3, S = 0$ and the radial operator identity $D_z^{(4,3)}(r^x/(1-r^2)) = -r^x V(r; x)/(1+r)^4$ canceling all powers of $(1 - r)$. |
| Proposition 12 | `generalization/refinement` | [RY16, Sec. 3, Eq. (3.10)]; [Ree26, Sec. 2, Eq. (2.8), and Sec. 10] (unrefereed, non-premise) | Extends the $d = 3$ diagonal ${}_4F_3$ recurrence to $\delta \neq 0$ as an $O(N)$ Volterra recurrence, proving uniqueness at $(\ell = 0, \Delta = 1)$ and $(\ell \ge 2, \tau = 1, \delta = 0)$ and cleared base cases. |
| Lemma 13 | `generalization/refinement` | [RY16, Eq. (3.10)]; [PC4312, Sec. 3, Thm. 1(a)]; [PC6652, Sec. 3.2, Thm. B]; [Ree26, Sec. 10, Lemmas 11–12] (unrefereed, non-premise) | Elementary uniform bounds $0 \le v_{2m} \le 1$, $0 \le (2\Delta - 1) v_{2m} \le 1$ ($\delta = 0$, stripped of $(1-r^2)^{-1}$), $(n+1)^3$ ($\delta^2 \le 5/4$), and $\lvert (2\Delta - 1) v_n\rvert \le (n+1)^4$ ($\ell = 0, \Delta \in [1/2, 1], \delta^2 \le 3/2$), plus geometric-ratio tail bound. |
| Lemma 14 | `independent re-derivation / rigorous certification of known result` | [DO04, Eq. (1.5) and Sec. 2, Eqs. (2.1)–(2.4)]; [HOR13, Sec. 2, Eqs. (2.3)–(2.5), (2.7), and Sec. 4] | Exact $(t, b)$ transverse Casimir recursion for $g^{0,0}$, $g^{\delta,\delta}$, and the $v^{\delta/2}$-conjugated block $\tilde{g}^{(\delta)}$, verified identically in `fmpq_mpoly_ctx`. |
| Lemma 15 | `restatement of known/textbook result` | Standard interval/Taylor-model arithmetic and calculus (cf. [Shm26b, Sec. 5]) | Explicit soundness verification of `TM1`/`TM2` operations, tapering, trimming, fixed-representative Taylor/MVT lower-bound enclosures, 1D completing-the-square, 2D PSD Hessian drop and Schur-complement bounds, exact binomial affine tail re-centering, and Sylvester's criterion. |
| Proposition 16 | `generalization/refinement` | [Ree26, Sec. 2–3, Sec. 8]; [Shm26b, Prop. 4.2] (unrefereed, non-premise) | Combines the four tile modes (`sc_eeee`, `sc_ssss`, `mixed_noperm`, `mixed_perm`), pole clearing, and exact coordinate-compressed rational coverage (including closed $\partial R_{\mathrm{inner}}$ and gap chain). |

---

## 2. CFT Axioms, Unitarity Bounds, and Endpoint Decoupling

### 2.1. Explicit axioms

We adopt the standard axioms of a unitary three-dimensional Euclidean CFT in radial quantization (cf. [PRER12, Sec. 1–2] and [HR13, Sec. 2–3]):

- **(C1) Hilbert space and conformal algebra.** The radial-quantization state space $\mathcal{H}$ is a complex Hilbert space with positive-definite inner product $\langle \cdot \mid \cdot \rangle$ (conjugate-linear in the first argument, linear in the second) carrying a unitary representation of the Euclidean conformal algebra $\mathfrak{so}(4, 1)$ with generators $D$, $P_\mu$, $K_\mu$, $M_{\mu\nu} = -M_{\nu\mu}$ ($\mu, \nu \in \{1, 2, 3\}$), satisfying the radial-quantization adjoints
  $$
  D^\dagger = D, \qquad P_\mu^\dagger = K_\mu, \qquad M_{\mu\nu}^\dagger = -M_{\mu\nu},
  $$
  and commutation relations
  $$
  [D, P_\mu] = P_\mu, \quad [D, K_\mu] = -K_\mu, \quad [P_\mu, P_\nu] = [K_\mu, K_\nu] = 0, \quad [D, M_{\mu\nu}] = 0,
  $$
  $$
  [K_\mu, P_\nu] = 2\delta_{\mu\nu} D - 2 M_{\mu\nu}, \qquad [M_{\mu\nu}, P_\rho] = \delta_{\nu\rho} P_\mu - \delta_{\mu\rho} P_\nu, \qquad [M_{\mu\nu}, K_\rho] = \delta_{\nu\rho} K_\mu - \delta_{\mu\rho} K_\nu,
  $$
  $$
  [M_{\mu\nu}, M_{\rho\sigma}] = \delta_{\nu\rho} M_{\mu\sigma} - \delta_{\mu\rho} M_{\nu\sigma} - \delta_{\nu\sigma} M_{\mu\rho} + \delta_{\mu\sigma} M_{\nu\rho}.
  $$
  The rotation subalgebra $\mathfrak{so}(3)$ integrates to a unitary representation $U$ of $\mathrm{Spin}(3)$ (and of $\mathrm{SO}(3)$ on the bosonic sector $\mathcal{H}_{\mathrm{bos}}$ generated by scalar-operator insertions).

- **(C2) Countable primary decomposition and unique vacuum.** The bosonic subspace $\mathcal{H}_{\mathrm{bos}}$ decomposes as an orthogonal Hilbert-space direct sum $\mathcal{H}_{\mathrm{bos}} = \widehat{\bigoplus}_{\mathcal{O}} \mathcal{V}_{\mathcal{O}}$ over a countable index set of conformal primary operators $\mathcal{O}$ (multiplicities allowed). Each multiplet $\mathcal{V}_{\mathcal{O}} = \widehat{\bigoplus}_{k=0}^\infty \mathcal{V}_{\mathcal{O}, k}$ is a lowest-weight module of scaling dimension $\Delta_{\mathcal{O}} \in \mathbb{R}$ and integer spin $\ell_{\mathcal{O}} \in \mathbb{Z}_{\ge 0}$: $D\rvert_{\mathcal{V}_{\mathcal{O}, k}} = (\Delta_{\mathcal{O}} + k)\,\mathrm{id}$, $K_\mu\rvert_{\mathcal{V}_{\mathcal{O}, 0}} = 0$, $\mathcal{V}_{\mathcal{O}, 0}$ is the $(2\ell_{\mathcal{O}} + 1)$-dimensional irreducible $\mathrm{SO}(3)$-representation of symmetric traceless rank-$\ell_{\mathcal{O}}$ tensors (with components $\lvert \mathcal{O}_{\mu_1 \dots \mu_\ell}\rangle$ transforming by $M_{\alpha\beta} \lvert \mathcal{O}_{\mu_1 \dots \mu_\ell}\rangle = \sum_{r=1}^\ell (\delta_{\beta\mu_r} \lvert \mathcal{O}_{\mu_1 \dots \alpha \dots \mu_\ell}\rangle - \delta_{\alpha\mu_r} \lvert \mathcal{O}_{\mu_1 \dots \beta \dots \mu_\ell}\rangle)$), and $\mathcal{V}_{\mathcal{O}, k} = \mathrm{span}\{P_{\nu_1}\cdots P_{\nu_k} v : v \in \mathcal{V}_{\mathcal{O}, 0}\}$. The identity (vacuum) $\mathbf{1}$ is the unique primary with $\Delta_{\mathcal{O}} = 0$, with $\ell_{\mathbf{1}} = 0$, unit vector $\lvert 0\rangle$, and $P_\mu \lvert 0\rangle = K_\mu \lvert 0\rangle = M_{\mu\nu}\lvert 0\rangle = D\lvert 0\rangle = 0$.

- **(C3) State-operator correspondence, reality, and correlation functions.** Each primary $\mathcal{O}$ corresponds to a local Euclidean primary field $\mathcal{O}_{\mu_1\dots\mu_\ell}(x)$ on $\mathbb{R}^3$ with $\mathcal{O}_{\mu_1\dots\mu_\ell}(0)\lvert 0\rangle = \lvert \mathcal{O}_{\mu_1\dots\mu_\ell}\rangle$ and $\partial_{\nu_1}\cdots \partial_{\nu_k}\mathcal{O}_{\mu_1\dots\mu_\ell}(0)\lvert 0\rangle = P_{\nu_1}\cdots P_{\nu_k}\lvert \mathcal{O}_{\mu_1\dots\mu_\ell}\rangle$. The space of local scalar primaries carries a conjugate-linear reality involution $\phi \mapsto \phi^*$ preserving scaling dimension and primality; a *real (Hermitian)* scalar primary satisfies $\phi^* = \phi$ and the radial-quantization conjugation $\phi(x)^\dagger = \lvert x\rvert^{-2\Delta_\phi} \phi(x/\lvert x\rvert^2)$ for $x \neq 0$. Euclidean $n$-point functions ($n \in \{2, 3, 4\}$) of bosonic primaries are smooth, conformally covariant (under $\mathrm{SO}_0(4, 1)$), and invariant under all permutations of operator-point pairs at pairwise distinct points in $\mathbb{R}^3$.

- **(C4) Radial-quantization states and conformal partial waves.** For any real scalar primaries $\phi_1, \phi_2$ and any distinct points $x_1, x_2$ in the open unit ball $B_1(0) = \{x \in \mathbb{R}^3 : \lvert x\rvert < 1\}$, the state $\phi_1(x_1)\phi_2(x_2)\lvert 0\rangle$ lies in $\mathcal{H}_{\mathrm{bos}}$ (with finite norm), depends symmetrically on $(\phi_1, x_1)$ and $(\phi_2, x_2)$, obeys the dilatation and rotation laws $\lambda^D \phi_1(x_1)\phi_2(x_2)\lvert 0\rangle = \lambda^{\Delta_1 + \Delta_2}\phi_1(\lambda x_1)\phi_2(\lambda x_2)\lvert 0\rangle$ for $\lambda \in (0, 1]$ and $U(R)\phi_1(x_1)\phi_2(x_2)\lvert 0\rangle = \phi_1(Rx_1)\phi_2(Rx_2)\lvert 0\rangle$ for $R \in \mathrm{SO}(3)$, and satisfies:
  1. For any real scalar primaries $\phi_1, \phi_2, \phi_3, \phi_4$ and distinct $x_1, x_2 \in B_1(0) \setminus \{0\}$, distinct $y_1, y_2 \in B_1(0) \setminus \{0\}$,
     $$
     \langle \phi_4(y_2)\phi_3(y_1) 0 \mid \phi_1(x_1)\phi_2(x_2) 0\rangle
     = \lvert y_1\rvert^{-2\Delta_3}\lvert y_2\rvert^{-2\Delta_4}
       \bigl\langle \phi_1(x_1)\phi_2(x_2)\phi_3(y_1/\lvert y_1\rvert^2)\phi_4(y_2/\lvert y_2\rvert^2)\bigr\rangle.
     $$
  2. For any primary $\mathcal{O}$ and distinct $y_1, y_2 \in B_1(0) \setminus \{0\}$,
     $$
     \bigl\langle \phi_1(y_1)\phi_2(y_2) 0 \;\big|\; P_{\nu_1}\cdots P_{\nu_k} \mathcal{O}_{\mu_1\dots\mu_\ell}\bigr\rangle
     = \lvert y_1\rvert^{-2\Delta_1}\lvert y_2\rvert^{-2\Delta_2}
       \left.\partial_{x_{\nu_1}}\cdots \partial_{x_{\nu_k}}
       \bigl\langle \phi_1(y_1/\lvert y_1\rvert^2)\phi_2(y_2/\lvert y_2\rvert^2)\mathcal{O}_{\mu_1\dots\mu_\ell}(x)\bigr\rangle\right\rvert_{x=0},
     $$
     and for a real scalar primary $\phi_3$ with $\lvert \phi_3\rangle = \phi_3(0)\lvert 0\rangle$, $\langle \phi_3 \mid \phi_1(x_1)\phi_2(x_2) 0\rangle = \lim_{R\to\infty} R^{2\Delta_3} \langle \phi_1(x_1)\phi_2(x_2)\phi_3(R e_3)\rangle$ and $\langle \phi_3 \mid \phi_3\rangle = \lim_{R\to\infty} R^{2\Delta_3}\langle \phi_3(0)\phi_3(R e_3)\rangle$.
  3. Letting $\Pi_{\mathcal{O}}: \mathcal{H}_{\mathrm{bos}} \to \mathcal{V}_{\mathcal{O}}$ denote the orthogonal projection onto $\mathcal{V}_{\mathcal{O}}$, the conformal partial wave obtained by inserting $\Pi_{\mathcal{O}}$ into (1) is conformally covariant (hence given by the prefactor of [HOR13, Eq. (1.1)] times a symmetric function $F_{\mathcal{O}}(z, \bar{z})$ of the cross-ratio variables $u = z\bar{z}$, $v = (1-z)(1-\bar{z})$) and obeys the quadratic and quartic conformal Casimir eigenvalue equations $\Delta_2 F_{\mathcal{O}} = c_2(\Delta_{\mathcal{O}}, \ell_{\mathcal{O}}) F_{\mathcal{O}}$ and $\Delta_4 F_{\mathcal{O}} = c_4(\Delta_{\mathcal{O}}, \ell_{\mathcal{O}}) F_{\mathcal{O}}$ of [DO04, Eq. (1.5) and Sec. 2, Eqs. (2.1)–(2.4)] and [HOR13, Sec. 2, Eqs. (2.3)–(2.7)] with $d = 3$ ($\varepsilon_{\mathrm{HOR}} = 1/2$), $a = -\Delta_{12}/2$, $b_{\mathrm{HOR}} = \Delta_{34}/2$. (Because the Casimir elements are central in $U(\mathfrak{so}(4,1))$, they act by the same scalars $c_2, c_4$ on every quotient of a Verma module, including short multiplets at the unitarity bound.)

We also recall the exact $\mathrm{SO}_0(4, 1)$-covariant form of scalar-scalar-spin-$\ell$ three-point functions in $d = 3$. Writing $\mathcal{O}(x; \zeta) := \mathcal{O}_{\mu_1\dots\mu_\ell}(x)\zeta^{\mu_1}\cdots \zeta^{\mu_\ell}$ for a complex null polarization vector $\zeta \in \mathbb{C}^3$ with $\zeta^2 := \sum_{\mu=1}^3 (\zeta^\mu)^2 = 0$, the conformal frame $(x_1, x_2, x_3) = (0, e_3, \infty)$ is stabilized by $\mathrm{SO}(2) \subset \mathrm{SO}(3)$ rotating about $e_3 = (0, 0, 1)$. Because the $\mathrm{SO}(2)$-invariant ($m = 0$) subspace of the spin-$\ell$ representation of $\mathrm{SO}(3)$ is one-dimensional, there is a *unique* conformally covariant tensor structure (even without spatial parity invariance): for pairwise distinct $x_1, x_2, x_3 \in \mathbb{R}^3$ and $\zeta^2 = 0$,
$$
\langle \phi_1(x_1)\phi_2(x_2)\mathcal{O}(x_3; \zeta)\rangle
= \lambda_{12\mathcal{O}}\,
  \frac{(\zeta \cdot Z_{12,3})^\ell}{\lvert x_{12}\rvert^{\Delta_1 + \Delta_2 - \Delta + \ell}\,
  \lvert x_{13}\rvert^{\Delta_1 + \Delta - \Delta_2 - \ell}\,
  \lvert x_{23}\rvert^{\Delta_2 + \Delta - \Delta_1 - \ell}},
\qquad
Z_{12,3}^\mu := \frac{x_{13}^\mu}{x_{13}^2} - \frac{x_{23}^\mu}{x_{23}^2},
\tag{2.1}
$$
where $x_{ij} := x_i - x_j$, $\Delta = \Delta_{\mathcal{O}}$, $\ell = \ell_{\mathcal{O}}$, and $\lambda_{12\mathcal{O}} \in \mathbb{C}$. Note that as $\zeta$ ranges over the null cone $\{\zeta \in \mathbb{C}^3 : \zeta^2 = 0\}$, the vectors $\lvert \mathcal{O}(0; \zeta)\rangle$ span $\mathcal{V}_{\mathcal{O}, 0}$ (since $\zeta_0 = (1, i, 0)$ is nonzero and null, and the $\mathrm{SO}(3, \mathbb{C})$-orbit of $\zeta_0^{\otimes \ell}$ spans the irreducible space of symmetric traceless rank-$\ell$ tensors; for $\ell = 0$, $\mathcal{O}(0; \zeta) = \mathcal{O}(0)$).

For a real non-identity scalar primary $\phi$, conformal invariance gives $\langle \phi(x)\phi(y)\rangle = c_\phi \lvert x - y\rvert^{-2\Delta_\phi}$, and by (C4)(2) and positive-definiteness of $\mathcal{H}$, $c_\phi = \langle \phi \mid \phi\rangle > 0$; rescaling $\phi \mapsto c_\phi^{-1/2}\phi$ gives $c_\phi = 1$. Moreover, if a one-dimensional complex space of scalar primaries (such as the relevant $\mathbb{Z}_2$-odd or $\mathbb{Z}_2$-even scalar space in (A2)–(A3)) is preserved by $\phi \mapsto \phi^*$, then for any nonzero $\phi$ in it, $\phi + \phi^*$ and $i(\phi - \phi^*)$ are real and not both zero, so a real unit-normalized generator always exists (unique up to sign).

### 2.2. Unitarity bounds, null states, and endpoint decoupling

**Lemma 4 (3D unitarity bounds and null-state norms).**
*Under (C1)–(C2), let $\mathcal{O}$ be a non-identity bosonic primary of dimension $\Delta$ and spin $\ell \in \mathbb{Z}_{\ge 0}$.*
1. *If $\ell = 0$, then $\Delta \ge 1/2$. Moreover, for any $\lvert \mathcal{O}\rangle \in \mathcal{V}_{\mathcal{O}, 0}$, $\lVert P^2 \lvert \mathcal{O}\rangle \rVert^2 = 12\Delta(2\Delta - 1)\lVert \lvert \mathcal{O}\rangle \rVert^2$, where $P^2 := \sum_{\mu=1}^3 P_\mu^2$. Hence if $\Delta = 1/2$, then $P^2 \lvert \mathcal{O}\rangle = 0$.*
2. *If $\ell \ge 1$, then $\Delta \ge \ell + 1$ (equivalently, the twist $\tau := \Delta - \ell \ge 1$). Moreover, for every multi-index $I = (\mu_2, \dots, \mu_\ell) \in \{1, 2, 3\}^{\ell - 1}$,*
   $$
   \Bigl\lVert \sum_{\beta=1}^3 P_\beta \lvert \mathcal{O}_{\beta, I}\rangle \Bigr\rVert^2
   = 2(\Delta - \ell - 1) \sum_{\alpha=1}^3 \bigl\lVert \lvert \mathcal{O}_{\alpha, I}\rangle \bigr\rVert^2.
   $$
   *Hence if $\Delta = \ell + 1$, then $\sum_{\beta=1}^3 P_\beta \lvert \mathcal{O}_{\beta, I}\rangle = 0$ for every $I$.*

*Proof.*
(1) Let $\lvert \mathcal{O}\rangle \in \mathcal{V}_{\mathcal{O}, 0}$ be nonzero. Since $K_\mu \lvert \mathcal{O}\rangle = 0$ and $M_{\mu\nu}\lvert \mathcal{O}\rangle = 0$, for each $\mu \in \{1, 2, 3\}$ we have
$$
\lVert P_\mu \lvert \mathcal{O}\rangle \rVert^2 = \langle \mathcal{O} \mid K_\mu P_\mu \lvert \mathcal{O}\rangle = \langle \mathcal{O} \mid (2D - 2M_{\mu\mu}) \lvert \mathcal{O}\rangle = 2\Delta \lVert \lvert \mathcal{O}\rangle \rVert^2 \ge 0,
$$
so $\Delta \ge 0$. Since $\mathbf{1}$ is the unique primary with $\Delta = 0$ by (C2), $\Delta > 0$. Next, for each $\alpha \in \{1, 2, 3\}$,
$$
K_\alpha P^2 \lvert \mathcal{O}\rangle
= \sum_{\beta=1}^3 \bigl([K_\alpha, P_\beta] P_\beta + P_\beta [K_\alpha, P_\beta]\bigr)\lvert \mathcal{O}\rangle
= \sum_{\beta=1}^3 (2\delta_{\alpha\beta} D - 2 M_{\alpha\beta}) P_\beta \lvert \mathcal{O}\rangle + 2\Delta P_\alpha \lvert \mathcal{O}\rangle.
$$
Using $D P_\alpha \lvert \mathcal{O}\rangle = (\Delta + 1) P_\alpha \lvert \mathcal{O}\rangle$ and $\sum_{\beta=1}^3 M_{\alpha\beta} P_\beta \lvert \mathcal{O}\rangle = \sum_{\beta=1}^3 (\delta_{\beta\beta} P_\alpha - \delta_{\alpha\beta} P_\beta)\lvert \mathcal{O}\rangle = 2 P_\alpha \lvert \mathcal{O}\rangle$ (in $d = 3$), we obtain $K_\alpha P^2 \lvert \mathcal{O}\rangle = \bigl(2(\Delta + 1) - 4 + 2\Delta\bigr) P_\alpha \lvert \mathcal{O}\rangle = 2(2\Delta - 1) P_\alpha \lvert \mathcal{O}\rangle$. Therefore, since $(P^2)^\dagger = \sum_{\alpha=1}^3 K_\alpha^2$,
$$
0 \le \lVert P^2 \lvert \mathcal{O}\rangle \rVert^2
= \sum_{\alpha=1}^3 \langle P_\alpha \mathcal{O} \mid K_\alpha P^2 \mathcal{O}\rangle
= 2(2\Delta - 1) \sum_{\alpha=1}^3 \lVert P_\alpha \lvert \mathcal{O}\rangle \rVert^2
= 12\Delta(2\Delta - 1) \lVert \lvert \mathcal{O}\rangle \rVert^2.
$$
Because $\Delta > 0$ and $\lVert \lvert \mathcal{O}\rangle \rVert > 0$, this forces $\Delta \ge 1/2$, and at $\Delta = 1/2$ positive-definiteness gives $P^2 \lvert \mathcal{O}\rangle = 0$.

(2) For $\ell \ge 1$ and any $I = (\mu_2, \dots, \mu_\ell)$ (empty when $\ell = 1$), using $K_\alpha \lvert \mathcal{O}_{\beta, I}\rangle = 0$,
$$
K_\alpha \sum_{\beta=1}^3 P_\beta \lvert \mathcal{O}_{\beta, I}\rangle
= 2\Delta \lvert \mathcal{O}_{\alpha, I}\rangle - 2 \sum_{\beta=1}^3 M_{\alpha\beta} \lvert \mathcal{O}_{\beta, I}\rangle.
$$
By the tensor action in (C2),
$$
\sum_{\beta=1}^3 M_{\alpha\beta} \lvert \mathcal{O}_{\beta, \mu_2\dots\mu_\ell}\rangle
= \sum_{\beta=1}^3 (\delta_{\beta\beta} \lvert \mathcal{O}_{\alpha, I}\rangle - \delta_{\alpha\beta} \lvert \mathcal{O}_{\beta, I}\rangle)
  + \sum_{r=2}^\ell \sum_{\beta=1}^3 \bigl(\delta_{\beta\mu_r}\lvert \mathcal{O}_{\beta, \mu_2\dots\alpha\dots\mu_\ell}\rangle - \delta_{\alpha\mu_r}\lvert \mathcal{O}_{\beta, \mu_2\dots\beta\dots\mu_\ell}\rangle\bigr).
$$
The first sum equals $2\lvert \mathcal{O}_{\alpha, I}\rangle$. In the second sum, each trace term $\sum_\beta \lvert \mathcal{O}_{\beta, \dots, \beta, \dots}\rangle$ vanishes by tracelessness, and $\lvert \mathcal{O}_{\mu_r, \dots, \alpha, \dots}\rangle = \lvert \mathcal{O}_{\alpha, I}\rangle$ by complete symmetry, contributing $(\ell - 1)\lvert \mathcal{O}_{\alpha, I}\rangle$. Hence $\sum_\beta M_{\alpha\beta}\lvert \mathcal{O}_{\beta, I}\rangle = (\ell + 1)\lvert \mathcal{O}_{\alpha, I}\rangle$, and $K_\alpha \sum_\beta P_\beta \lvert \mathcal{O}_{\beta, I}\rangle = 2(\Delta - \ell - 1)\lvert \mathcal{O}_{\alpha, I}\rangle$. Taking the inner product with $\lvert \mathcal{O}_{\alpha, I}\rangle$ and summing over $\alpha = 1, 2, 3$ yields the stated norm identity. Since $\mathcal{V}_{\mathcal{O}, 0} \neq \{0\}$, some $I$ has $\sum_\alpha \lVert \lvert \mathcal{O}_{\alpha, I}\rangle \rVert^2 > 0$, forcing $\Delta \ge \ell + 1$; at $\Delta = \ell + 1$, every $\sum_\beta P_\beta \lvert \mathcal{O}_{\beta, I}\rangle$ vanishes. $\square$

Note that if a descendant $Q(P)\lvert \mathcal{O}\rangle = 0$ in $\mathcal{H}$ (specifically $P^2\lvert \mathcal{O}\rangle = 0$ or $\sum_\beta P_\beta \lvert \mathcal{O}_{\beta, I}\rangle = 0$), then for any real scalar primaries $\phi_1, \phi_2$ and pairwise distinct $x_1, x_2, x_3 \in \mathbb{R}^3$, translating $x_3$ to $0$ and scaling by a constant $\kappa > 0$ so that $\kappa \lvert x_1 - x_3\rvert > 1$ and $\kappa \lvert x_2 - x_3\rvert > 1$ allows us to apply (C4)(2) with $y_i = \kappa^{-1}(x_i - x_3)/\lvert x_i - x_3\rvert^2 \in B_1(0) \setminus \{0\}$, yielding $Q(\partial_{x_3})\langle \phi_1(x_1)\phi_2(x_2)\mathcal{O}(x_3)\rangle = 0$ at all pairwise distinct points.

**Lemma 5 (Scalar unitarity-bound decoupling; cf. [Ree26, App. F, Lemma 14]).**
*Under (C1)–(C4), let $\phi$ be a real scalar primary of dimension $\Delta_\phi$, and let $\chi$ be a scalar primary of dimension $\Delta_\chi = 1/2$. Then $\lambda_{\phi\phi\chi} = 0$ in (2.1), and consequently $\Pi_\chi \bigl(\phi(x_1)\phi(x_2)\lvert 0\rangle\bigr) = 0$ for all distinct $x_1, x_2 \in B_1(0) \setminus \{0\}$.*

*Proof.* By (2.1) and permutation symmetry, for pairwise distinct $x_1, x_2, x_3 \in \mathbb{R}^3$,
$$
\langle \chi(x_1)\phi(x_2)\phi(x_3)\rangle
= \lambda_{\phi\phi\chi}\, \lvert x_{12}\rvert^{-1/2} \lvert x_{13}\rvert^{-1/2} \lvert x_{23}\rvert^{-2\Delta_\phi + 1/2}.
$$
In $\mathbb{R}^3$, for $x \neq 0$, $\partial_\mu \lvert x\rvert^{-1/2} = -\frac{1}{2} x_\mu \lvert x\rvert^{-5/2}$ and $\partial^2 \lvert x\rvert^{-1/2} = -\frac{1}{2}\bigl(3 - \frac{5}{2}\bigr)\lvert x\rvert^{-5/2} = -\frac{1}{4}\lvert x\rvert^{-5/2}$. Applying $\partial_{x_1}^2$ by the product rule,
$$
\begin{aligned}
\partial_{x_1}^2 \bigl(\lvert x_{12}\rvert^{-1/2}\lvert x_{13}\rvert^{-1/2}\bigr)
&= \left(-\frac{1}{4}\lvert x_{13}\rvert^2 - \frac{1}{4}\lvert x_{12}\rvert^2 + \frac{1}{2} x_{12}\cdot x_{13}\right) \lvert x_{12}\rvert^{-5/2}\lvert x_{13}\rvert^{-5/2} \\
&= -\frac{1}{4}\lvert x_{12} - x_{13}\rvert^2 \lvert x_{12}\rvert^{-5/2}\lvert x_{13}\rvert^{-5/2}
 = -\frac{1}{4}\lvert x_{23}\rvert^2 \lvert x_{12}\rvert^{-5/2}\lvert x_{13}\rvert^{-5/2},
\end{aligned}
$$
since $x_{12} - x_{13} = x_3 - x_2 = -x_{23}$. By Lemma 4(1) and the remark following it, $\partial_{x_1}^2 \langle \chi(x_1)\phi(x_2)\phi(x_3)\rangle = 0$ for all pairwise distinct $x_1, x_2, x_3$. Since $\lvert x_{23}\rvert > 0$, this forces $\lambda_{\phi\phi\chi} = 0$. Therefore $\langle \phi(x_1')\phi(x_2')\chi(x)\rangle \equiv 0$, so by (C4)(2) the state $\phi(x_1)\phi(x_2)\lvert 0\rangle$ (for all distinct $x_1, x_2 \in B_1(0) \setminus \{0\}$, and in particular for $x_1 = -sn, x_2 = sn$) is orthogonal to every $P_{\nu_1}\cdots P_{\nu_k}\lvert \chi\rangle$, hence to $\mathcal{V}_\chi$. $\square$

**Lemma 6 (Conserved-current decoupling for unequal external dimensions).**
*Under (C1)–(C4), let $\sigma, \varepsilon$ be real scalar primaries with $\delta := \Delta_\sigma - \Delta_\varepsilon \neq 0$, and let $J$ be a bosonic primary of spin $\ell \ge 1$ and dimension $\Delta = \ell + 1$ (twist $\tau = 1$). Then $\lambda_{\varepsilon\sigma J} = 0$ in (2.1), and $\Pi_J\bigl(\varepsilon(x_1)\sigma(x_2)\lvert 0\rangle\bigr) = 0$ for all distinct $x_1, x_2 \in B_1(0) \setminus \{0\}$.*

*Proof.* Introduce the three-dimensional Todorov differential operator on $\mathbb{C}[\zeta_1, \zeta_2, \zeta_3]$,
$$
D_\zeta^\mu := \left(\frac{1}{2} + \zeta \cdot \partial_\zeta\right)\partial_{\zeta_\mu} - \frac{1}{2}\zeta^\mu \partial_\zeta^2, \qquad \mu \in \{1, 2, 3\},
$$
where $\zeta \cdot \partial_\zeta = \sum_{\nu=1}^3 \zeta_\nu \partial_{\zeta_\nu}$ and $\partial_\zeta^2 = \sum_{\nu=1}^3 \partial_{\zeta_\nu}^2$. We verify two elementary properties:
1. *$D_\zeta^\mu$ preserves the ideal $(\zeta^2)$.* For any polynomial $q(\zeta)$, $\partial_{\zeta_\mu}(\zeta^2 q) = 2\zeta_\mu q + \zeta^2 \partial_{\zeta_\mu} q$ and $\partial_\zeta^2(\zeta^2 q) = 6q + 4(\zeta \cdot \partial_\zeta q) + \zeta^2 \partial_\zeta^2 q$. Since $(\frac{1}{2} + \zeta \cdot \partial_\zeta)(2\zeta_\mu q) = 3\zeta_\mu q + 2\zeta_\mu(\zeta \cdot \partial_\zeta q) = \frac{1}{2}\zeta_\mu(6q + 4\zeta \cdot \partial_\zeta q)$, we get $D_\zeta^\mu(\zeta^2 q) = \zeta^2\bigl[(\frac{5}{2} + \zeta\cdot\partial_\zeta)\partial_{\zeta_\mu} q - \frac{1}{2}\zeta_\mu \partial_\zeta^2 q\bigr] \in (\zeta^2)$. Thus $D_\zeta^\mu$ descends to a well-defined operator on polynomial functions restricted to the null cone $\zeta^2 = 0$ (as $\zeta^2$ is irreducible in $\mathbb{C}[\zeta_1, \zeta_2, \zeta_3]$, any polynomial vanishing on $\{\zeta^2 = 0\}$ lies in $(\zeta^2)$ by Hilbert's Nullstellensatz).
2. *Action on symmetric traceless tensors.* If $T(\zeta) = T_{\mu_1\dots\mu_\ell}\zeta^{\mu_1}\cdots \zeta^{\mu_\ell}$ with $T$ symmetric and traceless, then $\partial_\zeta^2 T = 0$ and $\partial_{\zeta_\mu} T = \ell T_{\mu\mu_2\dots\mu_\ell}\zeta^{\mu_2}\cdots \zeta^{\mu_\ell}$ is homogeneous of degree $\ell - 1$, so $D_\zeta^\mu T(\zeta) = \ell(\ell - \frac{1}{2}) T_{\mu\mu_2\dots\mu_\ell}\zeta^{\mu_2}\cdots \zeta^{\mu_\ell}$.

Now fix $x \in \mathbb{R}^3 \setminus \{0\}$ and $x_3 \in \mathbb{R}^3$ with $\lvert x_3\rvert > \lvert x\rvert$. By (2.1) (with $\phi_1 = \varepsilon$ at $x_3$, $\phi_2 = \sigma$ at $0$, $\mathcal{O} = J$ at $x$), on $\{\zeta^2 = 0\}$,
$$
\lvert x_3\rvert^{2\Delta_\varepsilon} \langle \varepsilon(x_3)\sigma(0) J(x; \zeta)\rangle
= \lambda_{\varepsilon\sigma J}\, \frac{\lvert x_3\rvert^{2\Delta_\varepsilon} \bigl(\zeta \cdot Z(x, x_3)\bigr)^\ell}{\lvert x_3\rvert^{\Delta_\varepsilon + \Delta_\sigma - \Delta + \ell}\, \lvert x_3 - x\rvert^{\Delta_\varepsilon + \Delta - \Delta_\sigma - \ell}\, \lvert x\rvert^{\Delta_\sigma + \Delta - \Delta_\varepsilon - \ell}},
$$
where $Z(x, x_3) = \frac{x_3 - x}{\lvert x_3 - x\rvert^2} + \frac{x}{\lvert x\rvert^2}$. Note that $(\Delta_\varepsilon + \Delta_\sigma - \Delta + \ell) + (\Delta_\varepsilon + \Delta - \Delta_\sigma - \ell) = 2\Delta_\varepsilon$. Both sides are polynomials in $\zeta$ agreeing on $\{\zeta^2 = 0\}$, so their difference lies in $(\zeta^2)$ for every $x \in \mathbb{R}^3 \setminus \{0, x_3\}$. Applying $\sum_{\mu=1}^3 \partial_{x_\mu} D_\zeta^\mu$ (which also preserves $(\zeta^2)$, since $\partial_{x_\mu}$ commutes with multiplication by $\zeta^2$) and restricting to $\zeta^2 = 0$, the left-hand side equals
$$
\ell\left(\ell - \frac{1}{2}\right) \lvert x_3\rvert^{2\Delta_\varepsilon} \sum_{\mu=1}^3 \partial_{x_\mu} \langle \varepsilon(x_3)\sigma(0) J_{\mu\mu_2\dots\mu_\ell}(x)\rangle \zeta^{\mu_2}\cdots \zeta^{\mu_\ell} = 0
$$
by Lemma 4(2) (since $\Delta = \ell + 1$). On the right-hand side, for $x$ in any compact subset of $\mathbb{R}^3 \setminus \{0\}$, as $\lvert x_3\rvert \to \infty$ we have $Z(x, x_3) \to x/x^2$ and $\lvert x_3\rvert/\lvert x_3 - x\rvert \to 1$ in $C^1$ (uniformly together with first $x$-derivatives), and $\lvert x\rvert^{-2\ell}\lvert x\rvert^{-(\Delta + \delta - \ell)} = (x^2)^{-\alpha}$ with $\alpha := (\Delta + \ell + \delta)/2$. Passing to the limit $\lvert x_3\rvert \to \infty$ gives, for every $x \neq 0$ and $\zeta^2 = 0$,
$$
0 = \lambda_{\varepsilon\sigma J} \sum_{\mu=1}^3 \partial_{x_\mu} D_\zeta^\mu \bigl[(\zeta \cdot x)^\ell (x^2)^{-\alpha}\bigr].
$$
For $\ell = 1$, $D_\zeta^\mu(\zeta \cdot x) = \frac{1}{2} x_\mu$, so $\sum_\mu \partial_{x_\mu}\bigl[\frac{1}{2} x_\mu (x^2)^{-\alpha}\bigr] = \frac{1}{2}(3 - 2\alpha)(x^2)^{-\alpha}$. For $\ell \ge 2$,
$$
D_\zeta^\mu (\zeta \cdot x)^\ell = \ell\left(\ell - \frac{1}{2}\right) x_\mu (\zeta \cdot x)^{\ell - 1} - \frac{1}{2}\ell(\ell - 1)\zeta_\mu x^2 (\zeta \cdot x)^{\ell - 2}.
$$
Multiplying by $(x^2)^{-\alpha}$, applying $\sum_{\mu=1}^3 \partial_{x_\mu}$, and using $\sum_\mu \zeta_\mu \partial_{x_\mu}(\zeta \cdot x)^{\ell - 2} = (\ell - 2)\zeta^2 (\zeta \cdot x)^{\ell - 3} = 0$ on $\zeta^2 = 0$ (and identically $0$ for $\ell = 2$) together with $\sum_\mu \zeta_\mu \partial_{x_\mu}(x^2)^{1-\alpha} = 2(1 - \alpha)(\zeta \cdot x)(x^2)^{-\alpha}$, we obtain on $\zeta^2 = 0$:
$$
\begin{aligned}
\sum_{\mu=1}^3 \partial_{x_\mu} D_\zeta^\mu \bigl[(\zeta \cdot x)^\ell (x^2)^{-\alpha}\bigr]
&= \ell\left[\left(\ell - \frac{1}{2}\right)(\ell + 2 - 2\alpha) - (\ell - 1)(1 - \alpha)\right] (\zeta \cdot x)^{\ell - 1} (x^2)^{-\alpha} \\
&= \frac{1}{2}\ell^2 (2\ell + 1 - 2\alpha)(\zeta \cdot x)^{\ell - 1} (x^2)^{-\alpha} \\
&= \frac{1}{2}\ell^2 (\ell + 1 - \Delta - \delta)(\zeta \cdot x)^{\ell - 1} (x^2)^{-\alpha},
\end{aligned}
$$
which also agrees with the $\ell = 1$ formula above. Setting $\Delta = \ell + 1$, $x = (1, 0, 0)$, and $\zeta = (1, i, 0)$ (so $\zeta^2 = 0$, $x^2 = 1$, $\zeta \cdot x = 1$) yields $-\frac{1}{2}\ell^2 \delta\,\lambda_{\varepsilon\sigma J} = 0$. Since $\ell \ge 1$ and $\delta \neq 0$, $\lambda_{\varepsilon\sigma J} = 0$. By (2.1) and (C4)(2), $\varepsilon(x_1)\sigma(x_2)\lvert 0\rangle$ is orthogonal to $\mathcal{V}_J$ for all distinct $x_1, x_2 \in B_1(0) \setminus \{0\}$. $\square$

*Proof of the parity statement in Remark 1.1.* Suppose a unitary involution $\mathcal{P}$ fixes $\lvert 0\rangle$, preserves $\mathcal{H}_{\mathrm{bos}}$, commutes with $\mathbb{Z}_2$, $D$, and $M_{\mu\nu}$, anticommutes with $P_\mu$ and $K_\mu$, and satisfies $\mathcal{P}\phi(x)\mathcal{P}^{-1} = p_\phi \phi(-x)$ for parity-eigenstate scalar primaries $\phi$ ($p_\phi \in \{+1, -1\}$). Because $\mathbb{Z}_2$ and $\mathcal{P}$ are commuting unitary involutions that commute with $D$ and $M_{\mu\nu}$ and preserve $\bigcap_{\mu=1}^3 \ker K_\mu$, the orthogonal projections $\frac{1}{2}(1 \pm \mathcal{P})$ split each $(\Delta, \ell)$ $\mathbb{Z}_2$-eigen-primary subspace orthogonally into $\mathrm{SO}(3)$-invariant $\mathcal{P}$-eigenspaces; since $P_\mu^\dagger = K_\mu$ and the $\mathfrak{so}(4, 1)$ commutators keep descendants of orthogonal $\mathrm{SO}(3)$-invariant primary subspaces orthogonal, we choose the orthogonal primary decomposition of (C2) in joint $(\mathbb{Z}_2, \mathcal{P})$-eigenmultiplets (with $\mathcal{P}$ acting as $p_{\mathcal{O}} \in \{+1, -1\}$ on $\mathcal{V}_{\mathcal{O}, 0}$ and $(-1)^k p_{\mathcal{O}}$ on $\mathcal{V}_{\mathcal{O}, k}$). For any scalar primary $\mathcal{O}$ ($\ell = 0$) of parity $p_{\mathcal{O}}$, $\langle \phi_1(x_1)\phi_2(x_2)\mathcal{O}(x_3)\rangle = p_{\phi_1} p_{\phi_2} p_{\mathcal{O}} \langle \phi_1(-x_1)\phi_2(-x_2)\mathcal{O}(-x_3)\rangle = p_{\phi_1} p_{\phi_2} p_{\mathcal{O}} \langle \phi_1(x_1)\phi_2(x_2)\mathcal{O}(x_3)\rangle$ by (2.1) (all distances $\lvert x_{ij}\rvert$ are unchanged). Thus $\lambda_{12\mathcal{O}} = 0$ unless $p_{\mathcal{O}} = p_{\phi_1} p_{\phi_2}$. Hence $\sigma \times \sigma$ contains only parity-even ($p_{\mathcal{O}} = p_\sigma^2 = +1$) scalars; in particular the forced $\varepsilon$ has $p_\varepsilon = +1$ (and is unique up to nonzero scalar multiple among parity-even non-identity relevant $\mathbb{Z}_2$-even scalar primaries); then $\varepsilon \times \varepsilon$ contains only parity-even scalars, and $\varepsilon \times \sigma$ contains only scalars of parity $p_\varepsilon p_\sigma = p_\sigma$. (Since $\mathcal{P}$ commutes with $\phi \mapsto \phi^*$ by assumption, it preserves the reality of the one-dimensional parity-even and parity-$p_\sigma$ eigenspaces, so real unit-normalized $\sigma, \varepsilon$ exist.)

---

## 3. Radial Expansion, Convergence, and the Five Crossing Equations

### 3.1. Symmetric radial configuration and positive $\rho$-expansion

For $z \in \mathbb{C} \setminus [1, \infty)$, define the radial coordinate [HR13, Sec. 3, Eq. (3.1)] using the principal branch of the square root ($\operatorname{Re}\sqrt{1 - z} > 0$):
$$
\rho(z) := \frac{z}{(1 + \sqrt{1 - z})^2}, \qquad z = \frac{4\rho}{(1 + \rho)^2}, \qquad 1 - z = \left(\frac{1 - \rho}{1 + \rho}\right)^2.
\tag{3.1}
$$
At the crossing-symmetric point $z = 1/2$,
$$
r_* := \rho(1/2) = \frac{1/2}{(1 + 1/\sqrt{2})^2} = 3 - 2\sqrt{2}.
\tag{3.2}
$$
Note that $(11/4)^2 = 121/16 < 8 < 289/36 = (17/6)^2$, so $1/6 < r_* < 1/4$.

Let $\sigma$ and $\varepsilon$ be real unit-normalized scalar primaries of dimensions $\Delta_\sigma, \Delta_\varepsilon$, and set
$$
\delta := \Delta_\sigma - \Delta_\varepsilon, \qquad \bar{\Delta} := \frac{\Delta_\sigma + \Delta_\varepsilon}{2}.
$$
Following [HOR13, Eq. (1.1)], write each four-point function of $(\phi_1, \phi_2, \phi_3, \phi_4) \in \{\sigma, \varepsilon\}^4$ as
$$
\langle \phi_1(x_1)\phi_2(x_2)\phi_3(x_3)\phi_4(x_4)\rangle
= \frac{1}{\lvert x_{12}\rvert^{\Delta_1 + \Delta_2}\lvert x_{34}\rvert^{\Delta_3 + \Delta_4}}
  \left(\frac{\lvert x_{24}\rvert}{\lvert x_{14}\rvert}\right)^{\Delta_{12}}
  \left(\frac{\lvert x_{14}\rvert}{\lvert x_{13}\rvert}\right)^{\Delta_{34}}
  G_{1234}(u, v),
\tag{3.3}
$$
with $\Delta_{ij} := \Delta_i - \Delta_j$, $u = \frac{x_{12}^2 x_{34}^2}{x_{13}^2 x_{24}^2}$, and $v = \frac{x_{14}^2 x_{23}^2}{x_{13}^2 x_{24}^2}$.

For $s \in (0, 1)$ and unit vectors $n, n' \in S^2 \subset \mathbb{R}^3$, consider the four pairwise distinct points
$$
x_1 = -s n, \qquad x_2 = s n, \qquad x_3 = n'/s, \qquad x_4 = -n'/s,
\tag{3.4}
$$
and put $r := s^2 \in (0, 1)$, $\eta := n \cdot n' = \cos\theta \in [-1, 1]$ ($\theta \in [0, \pi]$), and $\rho := r e^{i\theta}$, $\bar{\rho} := r e^{-i\theta}$. Then $\lvert x_{12}\rvert = 2s$, $\lvert x_{34}\rvert = 2/s$, $\lvert x_{13}\rvert^2 = \lvert x_{24}\rvert^2 = s^{-2}(1 + 2r\eta + r^2) = s^{-2}\lvert 1 + \rho\rvert^2$, and $\lvert x_{14}\rvert^2 = \lvert x_{23}\rvert^2 = s^{-2}(1 - 2r\eta + r^2) = s^{-2}\lvert 1 - \rho\rvert^2$. Hence
$$
u = \frac{16 r^2}{(1 + 2r\eta + r^2)^2} = z\bar{z}, \qquad
v = \frac{(1 - 2r\eta + r^2)^2}{(1 + 2r\eta + r^2)^2} = (1 - z)(1 - \bar{z}),
\tag{3.5}
$$
where $z = 4\rho/(1 + \rho)^2$ and $\bar{z} = 4\bar{\rho}/(1 + \bar{\rho})^2 = z^*$ (note $1 + \rho \neq 0$ and $1 - \rho \neq 0$ since $r < 1$, and $\operatorname{Re}\frac{1-\rho}{1+\rho} = \frac{1 - r^2}{\lvert 1 + \rho\rvert^2} > 0$, so $\rho(z) = \rho$ and $z \in \mathbb{C} \setminus ([1, \infty) \cup \{0\})$).

For any pair of real scalar primaries $(\phi_1, \phi_2)$, define the state
$$
\lvert \psi_{12}(s, n)\rangle := (2s)^{\Delta_1 + \Delta_2} \phi_1(-sn)\phi_2(sn)\lvert 0\rangle \in \mathcal{H}_{\mathrm{bos}}.
$$
By (C4)(1) and (3.3)–(3.5), since $(2s)^{\Delta_1 + \Delta_2} (2s)^{\Delta_3 + \Delta_4} s^{-2(\Delta_3 + \Delta_4)} = (2s)^{\Delta_1 + \Delta_2} (2/s)^{\Delta_3 + \Delta_4} = \lvert x_{12}\rvert^{\Delta_1 + \Delta_2}\lvert x_{34}\rvert^{\Delta_3 + \Delta_4}$, we obtain directly:
- $\langle \psi_{\sigma\sigma}(s, n') \mid \psi_{\sigma\sigma}(s, n)\rangle = G_{\sigma\sigma\sigma\sigma}(u, v)$,
- $\langle \psi_{\varepsilon\varepsilon}(s, n') \mid \psi_{\varepsilon\varepsilon}(s, n)\rangle = G_{\varepsilon\varepsilon\varepsilon\varepsilon}(u, v)$,
- $\langle \psi_{\varepsilon\varepsilon}(s, n') \mid \psi_{\sigma\sigma}(s, n)\rangle = G_{\sigma\sigma\varepsilon\varepsilon}(u, v)$,
- $\langle \psi_{\varepsilon\sigma}(s, n') \mid \psi_{\varepsilon\sigma}(s, n)\rangle = v^{\delta/2} G_{\varepsilon\sigma\sigma\varepsilon}(u, v) =: \widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}(u, v)$, because for $(\varepsilon, \sigma, \sigma, \varepsilon)$ we have $\Delta_{12} = -\delta$, $\Delta_{34} = \delta$, and $(\lvert x_{24}\rvert/\lvert x_{14}\rvert)^{-\delta}(\lvert x_{14}\rvert/\lvert x_{13}\rvert)^\delta = (\lvert x_{14}\rvert/\lvert x_{13}\rvert)^{2\delta} = v^{\delta/2}$ (since $v = (\lvert x_{14}\rvert/\lvert x_{13}\rvert)^4$),
- $\langle \psi_{\varepsilon\sigma}(s, n') \mid \psi_{\varepsilon\sigma}(s, -n)\rangle = G_{\sigma\varepsilon\sigma\varepsilon}(u, v)$, because $\lvert \psi_{\varepsilon\sigma}(s, -n)\rangle = \lvert \psi_{\sigma\varepsilon}(s, n)\rangle$ by permutation symmetry, and for $(\sigma, \varepsilon, \sigma, \varepsilon)$ we have $\Delta_{12} = \Delta_{34} = \delta$, giving $(\lvert x_{24}\rvert/\lvert x_{14}\rvert)^\delta (\lvert x_{14}\rvert/\lvert x_{13}\rvert)^\delta = (\lvert x_{24}\rvert/\lvert x_{13}\rvert)^\delta = 1$.

Let $P_j$ denote the degree-$j$ Legendre polynomial normalized by $P_j(1) = 1$.

**Lemma 7 (Positive radial expansion, spin parity, and $2 \times 2$ PSD couplings).**
*Assume (C1)–(C4) and let $\sigma, \varepsilon$ be real unit-normalized scalar primaries (for parts concerning a single correlator $\langle \phi\phi\phi\phi\rangle$, only one real unit-normalized scalar primary $\phi$ is needed). Write $r = s^2 \in (0, 1)$, $\eta = n \cdot n' \in [-1, 1]$, and $(u, v)$ as in (3.5).*
1. *(Mixed channel.) For every primary $\mathcal{O}$ with $\lambda_{\varepsilon\sigma\mathcal{O}} \neq 0$, there exist $p_{\mathcal{O}} > 0$ and real coefficients $B_{k, j}^{\mathcal{O}} \ge 0$ ($k \in \mathbb{Z}_{\ge 0}$, $0 \le j \le \ell_{\mathcal{O}} + k$) with $B_{0, \ell_{\mathcal{O}}}^{\mathcal{O}} = 1$, $B_{0, j}^{\mathcal{O}} = 0$ for $j < \ell_{\mathcal{O}}$, and $B_{k, j}^{\mathcal{O}} = 0$ whenever $j \not\equiv \ell_{\mathcal{O}} + k \pmod 2$, such that*
   $$
   \langle \psi_{\varepsilon\sigma}(s, n') \mid \Pi_{\mathcal{O}} \mid \psi_{\varepsilon\sigma}(s, n)\rangle
   = p_{\mathcal{O}}\, \tilde{g}_{\mathcal{O}}(r, \eta),
   \qquad
   \tilde{g}_{\mathcal{O}}(r, \eta) := (4r)^{\Delta_{\mathcal{O}}} \sum_{k=0}^\infty \sum_{j=0}^{\ell_{\mathcal{O}} + k} B_{k, j}^{\mathcal{O}} r^k P_j(\eta),
   \tag{3.6}
   $$
   *and*
   $$
   \langle \psi_{\varepsilon\sigma}(s, n') \mid \Pi_{\mathcal{O}} \mid \psi_{\varepsilon\sigma}(s, -n)\rangle
   = p_{\mathcal{O}}\, \tilde{g}_{\mathcal{O}}(r, -\eta)
   = p_{\mathcal{O}}\, (-1)^{\ell_{\mathcal{O}}} g_{\mathcal{O}}^{\delta, \delta}(r, \eta),
   \tag{3.7}
   $$
   *where $g_{\mathcal{O}}^{\delta, \delta}(r, \eta) := (-1)^{\ell_{\mathcal{O}}} \tilde{g}_{\mathcal{O}}(r, -\eta) = (4r)^{\Delta_{\mathcal{O}}} \sum_{k, j} (-1)^k B_{k, j}^{\mathcal{O}} r^k P_j(\eta)$ satisfies $g_{\mathcal{O}}^{\delta, \delta}(r, 1) = (4r)^{\Delta_{\mathcal{O}}}(1 + O(r)) = z^{\Delta_{\mathcal{O}}}(1 + O(z))$. If $\lambda_{\varepsilon\sigma\mathcal{O}} = 0$, then $\Pi_{\mathcal{O}}\lvert \psi_{\varepsilon\sigma}(s, n)\rangle = 0$ (set $p_{\mathcal{O}} := 0$). Moreover, $\sum_{\mathcal{O}} p_{\mathcal{O}} (4r)^{\Delta_{\mathcal{O}}} \sum_{k, j} B_{k, j}^{\mathcal{O}} r^k = \lVert \lvert \psi_{\varepsilon\sigma}(s, e_3)\rangle \rVert^2 < \infty$ for every $r \in (0, 1)$.*
2. *(Equal-external channels.) For every primary $\mathcal{O}$ with $(\lambda_{\sigma\sigma\mathcal{O}}, \lambda_{\varepsilon\varepsilon\mathcal{O}}) \neq (0, 0)$, the spin $\ell_{\mathcal{O}}$ is even, and there exist constants $\tilde{\lambda}_{\sigma\sigma\mathcal{O}}, \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}} \in \mathbb{C}$ (proportional by a single positive constant to $\lambda_{\sigma\sigma\mathcal{O}}, \lambda_{\varepsilon\varepsilon\mathcal{O}}$) and real coefficients $B_{k, j}^{\mathcal{O}, 0} \ge 0$ ($k \in 2\mathbb{Z}_{\ge 0}$, $0 \le j \le \ell_{\mathcal{O}} + k$, $j$ even) with $B_{0, \ell_{\mathcal{O}}}^{\mathcal{O}, 0} = 1$ and $B_{0, j}^{\mathcal{O}, 0} = 0$ for $j < \ell_{\mathcal{O}}$, such that for all $a, b \in \{\sigma, \varepsilon\}$,*
   $$
   \langle \psi_{bb}(s, n') \mid \Pi_{\mathcal{O}} \mid \psi_{aa}(s, n)\rangle
   = \tilde{\lambda}_{bb\mathcal{O}}\, \overline{\tilde{\lambda}_{aa\mathcal{O}}}\, g_{\mathcal{O}}^{0, 0}(r, \eta),
   \qquad
   g_{\mathcal{O}}^{0, 0}(r, \eta) := (4r)^{\Delta_{\mathcal{O}}} \sum_{\substack{k \ge 0 \\ k\text{ even}}} \sum_{\substack{0 \le j \le \ell_{\mathcal{O}} + k \\ j\text{ even}}} B_{k, j}^{\mathcal{O}, 0} r^k P_j(\eta).
   \tag{3.8}
   $$
   *Here $B_{k, j}^{\mathcal{O}, 0} := 0$ for odd $k$ or odd $j$; if $(\lambda_{\sigma\sigma\mathcal{O}}, \lambda_{\varepsilon\varepsilon\mathcal{O}}) = (0, 0)$, then $\Pi_{\mathcal{O}}\lvert \psi_{aa}(s, n)\rangle = 0$ for both $a$ and we set $\tilde{\lambda}_{aa\mathcal{O}} := 0$. In particular, the real symmetric $2 \times 2$ matrix*
   $$
   L_{\mathcal{O}} := \begin{pmatrix} \lvert \tilde{\lambda}_{\sigma\sigma\mathcal{O}}\rvert^2 & \operatorname{Re}(\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}}) \\ \operatorname{Re}(\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}}) & \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\rvert^2 \end{pmatrix}
   $$
   *is positive semidefinite. For $\mathcal{O} = \mathbf{1}$, $\tilde{\lambda}_{\sigma\sigma\mathbf{1}} = \tilde{\lambda}_{\varepsilon\varepsilon\mathbf{1}} = 1$ and $g_{\mathbf{1}}^{0, 0} \equiv 1$. For a real unit-normalized scalar primary $\mathcal{O} = \varepsilon$, $\tilde{\lambda}_{\sigma\sigma\varepsilon} = \lambda_{\sigma\sigma\varepsilon} \in \mathbb{R}$ and $\tilde{\lambda}_{\varepsilon\varepsilon\varepsilon} = \lambda_{\varepsilon\varepsilon\varepsilon} \in \mathbb{R}$, while in part (1) for $\mathcal{O} = \sigma$ we have $p_\sigma = \lambda_{\sigma\sigma\varepsilon}^2$. For each $a \in \{\sigma, \varepsilon\}$ and $r \in (0, 1)$, $\sum_{\mathcal{O}} \lvert \tilde{\lambda}_{aa\mathcal{O}}\rvert^2 (4r)^{\Delta_{\mathcal{O}}} \sum_{k, j} B_{k, j}^{\mathcal{O}, 0} r^k = \lVert \lvert \psi_{aa}(s, e_3)\rangle \rVert^2 < \infty$.*

*Proof.*
Fix $s_0 \in (0, 1)$. For any $s \in (0, s_0]$ and any pair $(\phi_1, \phi_2)$, the dilatation law in (C4) gives $\lvert \psi_{12}(s, n)\rangle = (s/s_0)^D \lvert \psi_{12}(s_0, n)\rangle$. Letting $\Pi_{\mathcal{O}, k}$ be the orthogonal projection onto $\mathcal{V}_{\mathcal{O}, k}$, the vector $\lvert u_{12; \mathcal{O}, k}(n)\rangle := s^{-(\Delta_{\mathcal{O}} + k)} \Pi_{\mathcal{O}, k} \lvert \psi_{12}(s, n)\rangle \in \mathcal{V}_{\mathcal{O}, k}$ is independent of $s \in (0, 1)$ (since any two $s, s' \in (0, 1)$ are both $\le \max(s, s') < 1$).

By (C2), $\mathcal{V}_{\mathcal{O}, k}$ is a finite-dimensional unitary $\mathrm{SO}(3)$-module and a quotient of $\mathrm{Sym}^k(W_1) \otimes W_{\ell_{\mathcal{O}}}$, where $W_j$ denotes the spin-$j$ irrep of $\mathrm{SO}(3)$. By repeated application of Clebsch–Gordan branching $W_1 \otimes W_m \cong W_{m+1} \oplus W_m \oplus W_{m-1}$ for $m \ge 1$ (and $W_1 \otimes W_0 \cong W_1$), every irreducible summand $W_j$ of $\mathcal{V}_{\mathcal{O}, k}$ has $0 \le j \le \ell_{\mathcal{O}} + k$, and for $k = 0$ only $j = \ell_{\mathcal{O}}$ appears (with multiplicity $1$). Decompose $\mathcal{V}_{\mathcal{O}, k} = \bigoplus_{j=0}^{\ell_{\mathcal{O}} + k} \bigoplus_{\alpha=1}^{m_{k, j}} W_{k, j, \alpha}$ orthogonally into irreducible spin-$j$ subspaces.

Since $U(R)\lvert u_{12; \mathcal{O}, k}(e_3)\rangle = \lvert u_{12; \mathcal{O}, k}(R e_3)\rangle$, the vector $\lvert u_{12; \mathcal{O}, k}(e_3)\rangle$ is fixed by $\mathrm{SO}(2) = \mathrm{Stab}_{\mathrm{SO}(3)}(e_3)$. In each $W_{k, j, \alpha}$, the $\mathrm{SO}(2)$-invariant subspace is one-dimensional; pick a unit vector $\lvert e_{k, j, \alpha}\rangle$ spanning it, so $\Pi_{W_{k, j, \alpha}}\lvert u_{12; \mathcal{O}, k}(e_3)\rangle = c_{12; \mathcal{O}, k, j, \alpha} \lvert e_{k, j, \alpha}\rangle$ with $c_{12; \mathcal{O}, k, j, \alpha} \in \mathbb{C}$. Choosing $R, R' \in \mathrm{SO}(3)$ with $R e_3 = n$ and $R' e_3 = n'$,
$$
\langle u_{12; \mathcal{O}, k}(n') \mid \Pi_{W_{k, j, \alpha}} \mid u_{12; \mathcal{O}, k}(n)\rangle
= \lvert c_{12; \mathcal{O}, k, j, \alpha}\rvert^2 \langle e_{k, j, \alpha} \mid U((R')^{-1} R) \mid e_{k, j, \alpha}\rangle.
$$
For $g \in \mathrm{SO}(3)$, the zonal spherical function $g \mapsto \langle e_{k, j, \alpha} \mid U(g) \mid e_{k, j, \alpha}\rangle$ is $\mathrm{SO}(2)$-bi-invariant, so it defines a smooth function $f(e_3 \cdot g e_3)$ on $[-1, 1]$ satisfying the Legendre equation (from the $\mathrm{SO}(3)$ Casimir eigenvalue $j(j+1)$) with $f(1) = \lVert \lvert e_{k, j, \alpha}\rangle \rVert^2 = 1$; hence $f(\eta) = P_j(\eta)$, and $e_3 \cdot (R')^{-1} R e_3 = n' \cdot n = \eta$. Setting $C_{12; \mathcal{O}, k, j} := \sum_{\alpha=1}^{m_{k, j}} \lvert c_{12; \mathcal{O}, k, j, \alpha}\rvert^2 \ge 0$ and summing over the orthogonal decomposition of $\mathcal{V}_{\mathcal{O}}$ gives
$$
\langle \psi_{12}(s, n') \mid \Pi_{\mathcal{O}} \mid \psi_{12}(s, n)\rangle
= \sum_{k=0}^\infty \sum_{j=0}^{\ell_{\mathcal{O}} + k} C_{12; \mathcal{O}, k, j}\, r^{\Delta_{\mathcal{O}} + k} P_j(\eta),
$$
and setting $n = n' = e_3$ ($P_j(1) = 1$) and summing over $\mathcal{O}$ gives Parseval's identity $\sum_{\mathcal{O}, k, j} C_{12; \mathcal{O}, k, j} r^{\Delta_{\mathcal{O}} + k} = \lVert \lvert \psi_{12}(s, e_3)\rangle \rVert^2 < \infty$.

For the parity rule, apply (C4)(2) to $\lvert \psi_{12}(s, n)\rangle$ and $P_{\nu_1}\cdots P_{\nu_k}\lvert \mathcal{O}(0; \zeta)\rangle$ ($\zeta^2 = 0$):
$$
\langle \psi_{12}(s, n) \mid P_{\nu_1}\cdots P_{\nu_k} \mathcal{O}(0; \zeta)\rangle
= (2/s)^{\Delta_1 + \Delta_2} \left.\partial_{x_{\nu_1}}\cdots \partial_{x_{\nu_k}} F(n, x, \zeta)\right\rvert_{x=0},
\tag{3.9}
$$
where $F(n, x, \zeta) := \langle \phi_1(-n/s)\phi_2(n/s)\mathcal{O}(x; \zeta)\rangle$. By (2.1), $F(-n, -x, -\zeta) = F(n, x, \zeta)$ (since $Z(-x_1, -x_2, -x_3) = -Z(x_1, x_2, x_3)$ and all $\lvert x_{ij}\rvert$ are unchanged). Since $F$ is homogeneous of degree $\ell = \ell_{\mathcal{O}}$ in $\zeta$, $F(-n, -x, \zeta) = (-1)^\ell F(n, x, \zeta)$. Differentiating $k$ times in $x$ at $x = 0$ yields $(\partial_x^k F)(-n, 0, \zeta) = (-1)^{k+\ell}(\partial_x^k F)(n, 0, \zeta)$. Because $\{P_{\nu_1}\cdots P_{\nu_k}\lvert \mathcal{O}(0; \zeta)\rangle : \zeta^2 = 0\}$ spans $\mathcal{V}_{\mathcal{O}, k}$, it follows that $\Pi_{\mathcal{O}, k}\lvert \psi_{12}(s, -n)\rangle = (-1)^{k+\ell}\Pi_{\mathcal{O}, k}\lvert \psi_{12}(s, n)\rangle$. Taking the inner product with $\lvert \psi_{12}(s, n')\rangle$ and using $P_j(-\eta) = (-1)^j P_j(\eta)$ gives $\sum_j (-1)^j C_{12; \mathcal{O}, k, j} P_j(\eta) = (-1)^{k+\ell} \sum_j C_{12; \mathcal{O}, k, j} P_j(\eta)$ for all $\eta \in [-1, 1]$. By linear independence of $\{P_j\}$, $C_{12; \mathcal{O}, k, j} = 0$ whenever $j \not\equiv \ell + k \pmod 2$.

Next, check when $C_{12; \mathcal{O}, 0, \ell} = 0$. At $k = 0$, $x = 0$, $n = e_1 = (1, 0, 0)$, and $\zeta = (1, i, 0)$, we have $Z(-e_1/s, e_1/s, 0) = -2s e_1$, so $\zeta \cdot Z = -2s \neq 0$, and (3.9) together with (2.1) (using $\lvert x_{12}\rvert = 2/s$ and $\lvert x_{13}\rvert = \lvert x_{23}\rvert = 1/s$) gives
$$
\langle \psi_{12}(s, e_1) \mid \mathcal{O}(0; \zeta)\rangle
= \lambda_{12\mathcal{O}}\, (2/s)^{\Delta_1 + \Delta_2} (2/s)^{-(\Delta_1 + \Delta_2 - \Delta + \ell)} (1/s)^{-2(\Delta - \ell)} (-2s)^\ell
= (-1)^\ell (2s)^\Delta \lambda_{12\mathcal{O}}.
$$
Thus $\lambda_{12\mathcal{O}} = 0$ iff $\Pi_{\mathcal{O}, 0}\lvert \psi_{12}(s, n)\rangle = 0$ iff $C_{12; \mathcal{O}, 0, \ell} = 0$; and if $\lambda_{12\mathcal{O}} = 0$, then $F \equiv 0$, so $\Pi_{\mathcal{O}}\lvert \psi_{12}(s, n)\rangle = 0$.

For part (1), set $(\phi_1, \phi_2) = (\varepsilon, \sigma)$. When $\lambda_{\varepsilon\sigma\mathcal{O}} \neq 0$, put $p_{\mathcal{O}} := 4^{-\Delta_{\mathcal{O}}} C_{\varepsilon\sigma; \mathcal{O}, 0, \ell} > 0$ and $B_{k, j}^{\mathcal{O}} := C_{\varepsilon\sigma; \mathcal{O}, k, j} / C_{\varepsilon\sigma; \mathcal{O}, 0, \ell} \ge 0$. This gives (3.6). Replacing $n$ by $-n$ sends $\eta \mapsto -\eta$ and $P_j(-\eta) = (-1)^j P_j(\eta) = (-1)^{\ell + k} P_j(\eta)$ on every nonzero term, giving (3.7). For $\mathcal{O} = \sigma$ ($\ell = 0$, unit-normalized so $\lVert \lvert \sigma\rangle \rVert = 1$), $\Pi_{\sigma, 0}\lvert \psi_{\varepsilon\sigma}(s, e_3)\rangle = \langle \sigma \mid \psi_{\varepsilon\sigma}(s, e_3)\rangle \lvert \sigma\rangle$; by the $k = 0$ evaluation above, $\langle \psi_{\varepsilon\sigma}(s, e_3) \mid \sigma\rangle = \lambda_{\varepsilon\sigma\sigma} (2s)^{\Delta_\sigma}$, so $C_{\varepsilon\sigma; \sigma, 0, 0} r^{\Delta_\sigma} = \lvert \lambda_{\varepsilon\sigma\sigma}\rvert^2 4^{\Delta_\sigma} r^{\Delta_\sigma}$, giving $p_\sigma = \lvert \lambda_{\varepsilon\sigma\sigma}\rvert^2 = \lvert \lambda_{\sigma\sigma\varepsilon}\rvert^2$ (using permutation symmetry of $\langle \varepsilon\sigma\sigma\rangle = \langle \sigma\sigma\varepsilon\rangle$ in (2.1)).

For part (2), set $\phi_1 = \phi_2 = \phi_a$ ($a \in \{\sigma, \varepsilon\}$). By permutation symmetry, $\lvert \psi_{aa}(s, -n)\rangle = \lvert \psi_{aa}(s, n)\rangle$, so $(-1)^{k+\ell} = 1$ and $(-1)^j = 1$ whenever $C_{aa; \mathcal{O}, k, j} \neq 0$; taking $k = 0$ forces $\ell$ even, hence $k$ even as well. In (3.9) and (2.1) with $\Delta_1 = \Delta_2 = \Delta_a$, the factor $(2/s)^{2\Delta_a}$ cancels $\lvert x_{12}\rvert^{-2\Delta_a}$ identically, so
$$
\langle \psi_{aa}(s, n) \mid P_{\nu_1}\cdots P_{\nu_k} \mathcal{O}(0; \zeta)\rangle
= \lambda_{aa\mathcal{O}}\, K_{\mathcal{O}; \nu_1\dots\nu_k}(s, n, \zeta),
$$
where $K_{\mathcal{O}}$ depends on $(\Delta_{\mathcal{O}}, \ell_{\mathcal{O}})$ and is independent of $a \in \{\sigma, \varepsilon\}$. Suppose $(\lambda_{\sigma\sigma\mathcal{O}}, \lambda_{\varepsilon\varepsilon\mathcal{O}}) \neq (0, 0)$, say $\lambda_{a_0 a_0 \mathcal{O}} \neq 0$. Put $\lvert \xi_{\mathcal{O}}(s, n)\rangle := (\overline{\lambda_{a_0 a_0 \mathcal{O}}})^{-1} \Pi_{\mathcal{O}}\lvert \psi_{a_0 a_0}(s, n)\rangle \in \mathcal{V}_{\mathcal{O}}$. Then for both $a \in \{\sigma, \varepsilon\}$, $\Pi_{\mathcal{O}}\lvert \psi_{aa}(s, n)\rangle - \overline{\lambda_{aa\mathcal{O}}}\lvert \xi_{\mathcal{O}}(s, n)\rangle$ is orthogonal to the dense span of $\{P_{\nu_1}\cdots P_{\nu_k}\lvert \mathcal{O}(0; \zeta)\rangle\}$ in $\mathcal{V}_{\mathcal{O}}$, hence vanishes. Setting $\gamma_{\mathcal{O}} := \bigl(4^{-\Delta_{\mathcal{O}}} C_{a_0 a_0; \mathcal{O}, 0, \ell} / \lvert \lambda_{a_0 a_0 \mathcal{O}}\rvert^2\bigr)^{1/2} > 0$, $\tilde{\lambda}_{aa\mathcal{O}} := \gamma_{\mathcal{O}} \lambda_{aa\mathcal{O}}$, and $B_{k, j}^{\mathcal{O}, 0} := C_{a_0 a_0; \mathcal{O}, k, j} / C_{a_0 a_0; \mathcal{O}, 0, \ell} \ge 0$ yields (3.8). Writing $u_{\mathcal{O}} := (\operatorname{Re}\tilde{\lambda}_{\sigma\sigma\mathcal{O}}, \operatorname{Re}\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}})^T$ and $v_{\mathcal{O}} := (\operatorname{Im}\tilde{\lambda}_{\sigma\sigma\mathcal{O}}, \operatorname{Im}\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}})^T$, we have $L_{\mathcal{O}} = u_{\mathcal{O}} u_{\mathcal{O}}^T + v_{\mathcal{O}} v_{\mathcal{O}}^T \succeq 0$.

For $\mathcal{O} = \mathbf{1}$, $\langle \psi_{aa}(s, n) \mid 0\rangle = (2/s)^{2\Delta_a} \langle \phi_a(-n/s)\phi_a(n/s)\rangle = 1$ and $\mathcal{V}_{\mathbf{1}, k} = \{0\}$ for $k \ge 1$, so $\tilde{\lambda}_{aa\mathbf{1}} = 1$ and $g_{\mathbf{1}}^{0, 0} \equiv 1$. For $\mathcal{O} = \varepsilon$ (real, unit-normalized, $\lVert \lvert \varepsilon\rangle \rVert = 1$), (3.9) at $k = 0$ gives $\langle \psi_{aa}(s, e_3) \mid \varepsilon\rangle = \lambda_{aa\varepsilon}(2s)^{\Delta_\varepsilon}$, so $\gamma_\varepsilon = 1$ and $\tilde{\lambda}_{aa\varepsilon} = \lambda_{aa\varepsilon}$. Meanwhile, (C4)(2) gives
$$
\langle \varepsilon \mid \psi_{aa}(s, e_3)\rangle
= (2s)^{2\Delta_a} \lim_{R\to\infty} R^{2\Delta_\varepsilon} \lambda_{aa\varepsilon} (2s)^{\Delta_\varepsilon - 2\Delta_a} \lvert -s e_3 - R e_3\rvert^{-\Delta_\varepsilon} \lvert s e_3 - R e_3\rvert^{-\Delta_\varepsilon}
= \lambda_{aa\varepsilon} (2s)^{\Delta_\varepsilon}.
$$
Since $\langle \psi_{aa}(s, e_3) \mid \varepsilon\rangle = \overline{\langle \varepsilon \mid \psi_{aa}(s, e_3)\rangle}$, we obtain $\lambda_{aa\varepsilon} = \overline{\lambda_{aa\varepsilon}} \in \mathbb{R}$ for $a \in \{\sigma, \varepsilon\}$, and hence $p_\sigma = \lambda_{\sigma\sigma\varepsilon}^2$. $\square$

### 3.2. Holomorphic extension and term-by-term differentiation

Because $\rho(z)$ is holomorphic on $\mathbb{C} \setminus [1, \infty)$ and $1/6 < r_* = \rho(1/2) < 1/4$, there exists $\eta_0 \in (0, 1/4)$ such that on the closed disc $D_0 := \{z \in \mathbb{C} : \lvert z - 1/2\rvert \le \eta_0\}$, we have $\lvert \rho(z) - r_*\rvert \le 1/10$. Then every $z \in D_0$ satisfies $\operatorname{Re}\rho(z) \ge r_* - 1/10 > 1/15 > 0$, $\lvert \rho(z)\rvert \le r_* + 1/10 < 7/20 < 1/2$, and $\operatorname{Re}(1 - z) \ge 1/2 - \eta_0 > 1/4 > 0$. Moreover, $D_0$ is invariant under $z \mapsto 1 - z$ and $z \mapsto z^*$.

Using the principal branch of the logarithm on $\{\operatorname{Re} w > 0\}$, set $\ell_{\mathrm{rad}}(z) := \log(\rho(z)/r_*)$ (holomorphic on an open neighborhood of $D_0$, with $\ell_{\mathrm{rad}}(1/2) = 0$), and for independent complex variables $(z, \bar{z}) \in D_0 \times D_0$ define
$$
L_+(z, \bar{z}) := \frac{\ell_{\mathrm{rad}}(z) + \ell_{\mathrm{rad}}(\bar{z})}{2},
\qquad
L_-(z, \bar{z}) := \frac{\ell_{\mathrm{rad}}(z) - \ell_{\mathrm{rad}}(\bar{z})}{2},
$$
and for any real $E \ge 0$ and integer $j \ge 0$,
$$
\Phi_{E, j}(z, \bar{z}) := r_*^E \exp\bigl(E L_+(z, \bar{z})\bigr)\, P_j\bigl(\cosh L_-(z, \bar{z})\bigr).
\tag{3.10}
$$
On the Euclidean slice $\bar{z} = z^*$ with $\rho(z) = r e^{i\theta}$ ($\theta \in (-\pi/2, \pi/2)$), we have $r_* e^{L_+} = r$ and $L_- = i\theta$, so $\cosh L_- = \cos\theta = \eta$ and $\Phi_{E, j}(z, z^*) = r^E P_j(\eta)$. Furthermore, $\Phi_{E, j}(z, \bar{z}) = \Phi_{E, j}(\bar{z}, z)$ since $\cosh$ is even.

**Lemma 8 (Polydisc convergence and term-by-term differentiation).**
*For every real $E \ge 0$, every integer $j$ with $0 \le j \le E$, and every $(z, \bar{z}) \in D_0 \times D_0$,*
$$
\lvert \Phi_{E, j}(z, \bar{z})\rvert \le \left(\frac{1}{2}\right)^E.
\tag{3.11}
$$
*Consequently, under (C1)–(C4), replacing $r^{\Delta_{\mathcal{O}} + k} P_j(\eta)$ by $\Phi_{\Delta_{\mathcal{O}} + k, j}(z, \bar{z})$ in the expansions of $G_{\sigma\sigma\sigma\sigma}$, $G_{\varepsilon\varepsilon\varepsilon\varepsilon}$, $G_{\sigma\sigma\varepsilon\varepsilon}$, $\widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}$, and $G_{\sigma\varepsilon\sigma\varepsilon}$ (and of each individual block $g_{\mathcal{O}}^{0,0}$, $\tilde{g}_{\mathcal{O}}$, $g_{\mathcal{O}}^{\delta,\delta}$) yields triple series over $(\mathcal{O}, k, j)$ that converge absolutely and uniformly on $D_0 \times D_0$ to symmetric functions continuous on $D_0 \times D_0$ and holomorphic on an open neighborhood of $D_0 \times D_0$ (since $\operatorname{Re}\rho(z) > 1/15 > 0$ and $\lvert \rho(z)\rvert < 7/20 < 1/2$ hold strictly on the compact set $D_0$). For any $\alpha \in \mathbb{R}$, writing $(4v)^\alpha := \exp\bigl(\alpha \log(4(1-z)(1-\bar{z}))\bigr)$ (holomorphic on $D_0 \times D_0$), all partial derivatives $\partial_z^a \partial_{\bar{z}}^b$ at $(1/2, 1/2)$ may be taken term by term, and the resulting triple series of derivatives converge absolutely (hence may be rearranged and grouped by $\mathcal{O}$). More generally, the same bound $\lvert \Phi_{E, j}\rvert \le R^E$ applies on any compact polydisc in $(\mathbb{C} \setminus [1, \infty))^2$ where $\operatorname{Re}\rho > 0$ and $\lvert \rho\rvert \le R < 1$; in particular, every individual block is symmetric and holomorphic in an open neighborhood of every diagonal point $(z_0, z_0)$ with $z_0 \in (0, 1)$.*

*Proof.* From the Legendre generating function, for $\lvert \xi\rvert < 1$ and $\theta \in \mathbb{R}$,
$$
\sum_{j=0}^\infty P_j(\cos\theta)\,\xi^j
= (1 - 2\xi\cos\theta + \xi^2)^{-1/2}
= (1 - \xi e^{i\theta})^{-1/2}(1 - \xi e^{-i\theta})^{-1/2}
= \sum_{a, b = 0}^\infty c_a c_b\, \xi^{a+b} e^{i(a-b)\theta},
$$
where $c_a := \frac{(1/2)_a}{a!} > 0$ (with $(1/2)_0 = 1$). Extracting $[\xi^j]$ yields $P_j(\cos\theta) = \sum_{a=0}^j c_a c_{j-a} e^{i(2a-j)\theta}$. Both $P_j(\cosh w)$ and $\sum_{a=0}^j c_a c_{j-a} e^{(2a-j)w}$ are entire functions of $w \in \mathbb{C}$ agreeing on $i\mathbb{R}$, hence equal for all $w \in \mathbb{C}$; setting $w = 0$ gives $\sum_{a=0}^j c_a c_{j-a} = P_j(1) = 1$.

Substituting $w = L_-(z, \bar{z})$ into (3.10) and writing $\rho^\gamma := \exp(\gamma \log \rho)$ (so $\lvert \rho^\gamma\rvert = \lvert \rho\rvert^\gamma$ for $\gamma \in \mathbb{R}$),
$$
\Phi_{E, j}(z, \bar{z}) = \sum_{a=0}^j c_a c_{j-a}\, \rho(z)^{(E + 2a - j)/2}\, \rho(\bar{z})^{(E - 2a + j)/2}.
$$
Because $\lvert 2a - j\rvert \le j \le E$, both exponents $(E \pm (2a - j))/2$ are nonnegative. Whenever $\lvert \rho(z)\rvert, \lvert \rho(\bar{z})\rvert \le R$, we therefore have $\lvert \rho(z)\rvert^{(E+2a-j)/2}\lvert \rho(\bar{z})\rvert^{(E-2a+j)/2} \le R^E$, and since $c_a c_{j-a} > 0$ sums to $1$, $\lvert \Phi_{E, j}(z, \bar{z})\rvert \le R^E$. Taking $R = 1/2$ on $D_0 \times D_0$ proves (3.11).

For every term occurring in Lemma 7: if $\mathcal{O} = \mathbf{1}$, then $E = j = 0$; if $\mathcal{O} \neq \mathbf{1}$, then by Lemma 4, $\Delta_{\mathcal{O}} \ge \ell_{\mathcal{O}} + 1/2$ (both for $\ell_{\mathcal{O}} = 0$ and for $\ell_{\mathcal{O}} \ge 1$), so $j \le \ell_{\mathcal{O}} + k \le \Delta_{\mathcal{O}} + k - 1/2 = E - 1/2 < E$. Setting $s_R := \sqrt{R} \in (0, 1)$, Lemma 7 gives $\sum_{\mathcal{O}, k, j} p_{\mathcal{O}} 4^{\Delta_{\mathcal{O}}} B_{k, j}^{\mathcal{O}} R^{\Delta_{\mathcal{O}} + k} = \lVert \lvert \psi_{\varepsilon\sigma}(s_R, e_3)\rangle \rVert^2 < \infty$ (majorizing both $\widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}$ and $G_{\sigma\varepsilon\sigma\varepsilon}$, since $\lvert (-1)^j\rvert = 1$) and $\sum_{\mathcal{O}, k, j} \lvert \tilde{\lambda}_{aa\mathcal{O}}\rvert^2 4^{\Delta_{\mathcal{O}}} B_{k, j}^{\mathcal{O}, 0} R^{\Delta_{\mathcal{O}} + k} = \lVert \lvert \psi_{aa}(s_R, e_3)\rangle \rVert^2 < \infty$ for $a \in \{\sigma, \varepsilon\}$. For $G_{\sigma\sigma\varepsilon\varepsilon}$, the elementary inequality $\lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}}\rvert \le \frac{1}{2}(\lvert \tilde{\lambda}_{\sigma\sigma\mathcal{O}}\rvert^2 + \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\rvert^2)$ gives a finite majorant as well. (Notice also that $\operatorname{Re}(1 - z) > 1/4$ and $\lvert \operatorname{Im}(1 - z)\rvert \le \eta_0 < 1/4$, so $\operatorname{Re}((1-z)(1-\bar{z})) > 1/16 - 1/16 = 0$ on $D_0 \times D_0$; thus $\log(4(1-z)(1-\bar{z}))$ is single-valued and holomorphic on an open neighborhood of $D_0 \times D_0$, and $(4v)^\alpha$ is bounded there by some $M_\alpha < \infty$.)

By the Weierstrass $M$-test, all five triple series (and each single-block double series) converge absolutely and uniformly on $D_0 \times D_0$—and, because $\operatorname{Re}\rho(z) > 1/15$, $\lvert \rho(z)\rvert < 7/20 < 1/2$, and $\operatorname{Re}(1 - z) > 1/4$ hold strictly on the compact disc $D_0$, on the open polydisc $\{\lvert z - 1/2\rvert < \eta_0'\}^2 \supset D_0 \times D_0$ for some $\eta_0' \in (\eta_0, 1/4)$ by continuity—to symmetric holomorphic functions. By Cauchy's estimate on the torus $\{\lvert z - 1/2\rvert = \eta_0/2\}^2$, $\lvert \partial_z^a \partial_{\bar{z}}^b [(4v)^\alpha \Phi_{E, j}](1/2, 1/2)\rvert \le a! b! (\eta_0/2)^{-(a+b)} M_\alpha (1/2)^E$, so the triple series of every partial derivative at $(1/2, 1/2)$ converges absolutely and equals the derivative of the sum. Finally, for any $z_0 \in (0, 1)$, $\rho(z_0) \in (0, 1)$, so choosing $R = (1 + \rho(z_0))/2 \in (\rho(z_0), 1)$ and a small closed disc around $z_0$ mapped into $\{\operatorname{Re} w > 0, \lvert w\rvert \le R\}$ gives holomorphicity of each individual block near $(z_0, z_0)$. $\square$

### 3.3. The five rescaled crossing equations in $(t, b)$ coordinates

Introduce the symmetric crossing-point coordinates
$$
t := z + \bar{z} - 1, \qquad w := z - \bar{z}, \qquad b := w^2 = (z - \bar{z})^2,
\qquad \text{so} \qquad z = \frac{1 + t + w}{2}, \quad \bar{z} = \frac{1 + t - w}{2}.
\tag{3.12}
$$
Then $4u = (1 + t)^2 - b$ and $4v = (1 - t)^2 - b$. Any symmetric holomorphic function $H(z, \bar{z})$ near $(1/2, 1/2)$ is even in $w$, so its convergent Taylor series at $(t, w) = (0, 0)$ contains only even powers of $w$: $H = \sum_{m, k \ge 0} H_{m, k} t^m b^k$, where $H_{m, k} = [t^m b^k] H = \frac{1}{m!(2k)!}\partial_t^m \partial_w^{2k} H\rvert_{t=w=0}$ is a finite linear combination of $\partial_z^a \partial_{\bar{z}}^{m+2k-a} H(1/2, 1/2)$. Under crossing $(z, \bar{z}) \mapsto (1 - z, 1 - \bar{z})$, we have $(t, w, b) \mapsto (-t, -w, b)$ and $u \leftrightarrow v$.

**Proposition 9 (Five rescaled crossing equations; cf. [KPS14, Eqs. (3.7)–(3.11)]).**
*Under (C1)–(C4) and (A1), let $\sigma$ be a real unit-normalized $\mathbb{Z}_2$-odd scalar primary and $\varepsilon$ a real unit-normalized $\mathbb{Z}_2$-even scalar primary (if only one real unit-normalized scalar primary $\phi$ is given, without (A1), the first equation of (3.13) holds with $\sigma$ replaced by $\phi$ and the sum over all bosonic primaries with nonzero coupling in Lemma 7(2)). Let $\mathcal{S}_+$ (resp. $\mathcal{S}_-$) denote the set of $\mathbb{Z}_2$-even (resp. $\mathbb{Z}_2$-odd) primaries appearing with nonzero coupling in Lemma 7(2) (resp. Lemma 7(1)), and write $c_{\mathcal{O}} := \operatorname{Re}(\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}})$. Then for all integers $m, k \ge 0$, the following series converge absolutely and hold:*
$$
\begin{aligned}
\sum_{\mathcal{O} \in \mathcal{S}_+} \lvert \tilde{\lambda}_{\sigma\sigma\mathcal{O}}\rvert^2\, [t^m b^k]\bigl((4v)^{\Delta_\sigma} g_{\mathcal{O}}^{0,0}\bigr) &= 0 && (m \text{ odd}), \\
\sum_{\mathcal{O} \in \mathcal{S}_+} \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\rvert^2\, [t^m b^k]\bigl((4v)^{\Delta_\varepsilon} g_{\mathcal{O}}^{0,0}\bigr) &= 0 && (m \text{ odd}), \\
\sum_{\mathcal{O} \in \mathcal{S}_-} p_{\mathcal{O}}\, [t^m b^k]\bigl((4v)^{\bar{\Delta}} (-1)^{\ell_{\mathcal{O}}} g_{\mathcal{O}}^{\delta,\delta}\bigr) &= 0 && (m \text{ odd}), \\
\sum_{\mathcal{O} \in \mathcal{S}_+} c_{\mathcal{O}}\, [t^m b^k]\bigl((4v)^{\bar{\Delta}} g_{\mathcal{O}}^{0,0}\bigr)
+ \sum_{\mathcal{O} \in \mathcal{S}_-} p_{\mathcal{O}}\, [t^m b^k]\bigl((4v)^{\bar{\Delta}} \tilde{g}_{\mathcal{O}}\bigr) &= 0 && (m \text{ odd}), \\
\sum_{\mathcal{O} \in \mathcal{S}_+} c_{\mathcal{O}}\, [t^m b^k]\bigl((4v)^{\bar{\Delta}} g_{\mathcal{O}}^{0,0}\bigr)
- \sum_{\mathcal{O} \in \mathcal{S}_-} p_{\mathcal{O}}\, [t^m b^k]\bigl((4v)^{\bar{\Delta}} \tilde{g}_{\mathcal{O}}\bigr) &= 0 && (m \text{ even}).
\end{aligned}
\tag{3.13}
$$
*Moreover, every $\mathcal{O} \in \mathcal{S}_+$ has even spin $\ell_{\mathcal{O}}$, $\mathbf{1} \in \mathcal{S}_+$ has $\lvert \tilde{\lambda}_{\sigma\sigma\mathbf{1}}\rvert^2 = \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathbf{1}}\rvert^2 = c_{\mathbf{1}} = 1$, and for the isolated pair $(\varepsilon, \sigma)$ we have $\tilde{\lambda}_{\sigma\sigma\varepsilon} = \lambda_{\sigma\sigma\varepsilon} \in \mathbb{R}$, $\tilde{\lambda}_{\varepsilon\varepsilon\varepsilon} = \lambda_{\varepsilon\varepsilon\varepsilon} \in \mathbb{R}$, $c_\varepsilon = \lambda_{\sigma\sigma\varepsilon}\lambda_{\varepsilon\varepsilon\varepsilon}$, and $p_\sigma = \lambda_{\sigma\sigma\varepsilon}^2$.*

*Proof.* By (A1), the $\mathbb{Z}_2$ symmetry acts as $+1$ on $\lvert \psi_{\sigma\sigma}\rangle$ and $\lvert \psi_{\varepsilon\varepsilon}\rangle$ and as $-1$ on $\lvert \psi_{\varepsilon\sigma}\rangle$, and commutes with $\mathfrak{so}(4, 1)$, so we may choose the primary decomposition (C2) into $\mathbb{Z}_2$-eigenmultiplets; hence $\mathcal{S}_+$ contains only $\mathbb{Z}_2$-even primaries and $\mathcal{S}_-$ only $\mathbb{Z}_2$-odd primaries (in particular $\mathbf{1} \notin \mathcal{S}_-$).

For any $z \in D_0$, put $\bar{z} = z^*$, $u = z\bar{z}$, $v = (1-z)(1-\bar{z})$, and choose $x_1, x_2, x_3, x_4$ as in (3.4) realizing $\rho(z)$ (with $r = \lvert \rho(z)\rvert \in (0, 1/2)$ and $\eta = \operatorname{Re}\rho(z)/r \in [-1, 1]$). Swapping $x_1 \leftrightarrow x_3$ sends $(u, v) \mapsto (v, u)$, which corresponds to $(1 - z, 1 - z^*) \in D_0 \times D_0$ (also realized by a configuration of the form (3.4) since $\rho(1 - z)$ lies in the same disc with $0 < \lvert \rho(1-z)\rvert < 1/2$). Applying (3.3) and permutation symmetry $x_1 \leftrightarrow x_3$:
- For $\langle \phi_a(x_1)\phi_a(x_2)\phi_a(x_3)\phi_a(x_4)\rangle$ ($a \in \{\sigma, \varepsilon\}$): $(\lvert x_{12}\rvert\lvert x_{34}\rvert)^{-2\Delta_a} G_{aaaa}(u, v) = (\lvert x_{23}\rvert\lvert x_{14}\rvert)^{-2\Delta_a} G_{aaaa}(v, u)$, so $(4v)^{\Delta_a} G_{aaaa}(z, z^*) = (4u)^{\Delta_a} G_{aaaa}(1-z, 1-z^*)$.
- For $\langle \sigma(x_1)\varepsilon(x_2)\sigma(x_3)\varepsilon(x_4)\rangle$: the factor $(\lvert x_{24}\rvert/\lvert x_{13}\rvert)^\delta$ is invariant under $x_1 \leftrightarrow x_3$, so $(4v)^{\bar{\Delta}} G_{\sigma\varepsilon\sigma\varepsilon}(z, z^*) = (4u)^{\bar{\Delta}} G_{\sigma\varepsilon\sigma\varepsilon}(1-z, 1-z^*)$.
- For $\langle \sigma(x_1)\sigma(x_2)\varepsilon(x_3)\varepsilon(x_4)\rangle = \langle \varepsilon(x_3)\sigma(x_2)\sigma(x_1)\varepsilon(x_4)\rangle$: (3.3) gives
  $$
  \frac{G_{\sigma\sigma\varepsilon\varepsilon}(u, v)}{\lvert x_{12}\rvert^{2\Delta_\sigma}\lvert x_{34}\rvert^{2\Delta_\varepsilon}}
  = \frac{1}{(\lvert x_{23}\rvert\lvert x_{14}\rvert)^{2\bar{\Delta}}}
    \left(\frac{\lvert x_{24}\rvert}{\lvert x_{34}\rvert}\right)^{-\delta}
    \left(\frac{\lvert x_{34}\rvert}{\lvert x_{13}\rvert}\right)^{\delta}
    G_{\varepsilon\sigma\sigma\varepsilon}(v, u).
  $$
  Multiplying both sides by $\lvert x_{12}\rvert^{2\Delta_\sigma}\lvert x_{34}\rvert^{2\Delta_\varepsilon} v^{\bar{\Delta}}$ and using $2\Delta_\varepsilon + 2\delta = 2\Delta_\sigma$ and $2\bar{\Delta} + \delta = 2\Delta_\sigma$, the right-hand prefactor simplifies to
  $$
  \frac{\lvert x_{12}\rvert^{2\Delta_\sigma}\lvert x_{34}\rvert^{2\Delta_\varepsilon + 2\delta}}{(\lvert x_{13}\rvert\lvert x_{24}\rvert)^{2\bar{\Delta} + \delta}}
  = u^{\Delta_\sigma} = u^{\bar{\Delta}} u^{\delta/2}.
  $$
  Since $u^{\delta/2} G_{\varepsilon\sigma\sigma\varepsilon}(v, u) = \widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}(v, u)$ (as the second argument of $G_{\varepsilon\sigma\sigma\varepsilon}$ is $v' = u$), multiplying by $4^{\bar{\Delta}}$ yields
  $$
  (4v)^{\bar{\Delta}} G_{\sigma\sigma\varepsilon\varepsilon}(z, z^*) = (4u)^{\bar{\Delta}} \widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}(1 - z, 1 - z^*).
  $$
  Moreover, on $\bar{z} = z^*$, $(4v)^{\bar{\Delta}}$, $(4u)^{\bar{\Delta}}$, $g_{\mathcal{O}}^{0,0}(z, z^*)$, and $\widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}(1-z, 1-z^*)$ are all real, so taking the real part replaces $\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}}$ by $c_{\mathcal{O}}$; define $G_{\sigma\sigma\varepsilon\varepsilon}^{\mathrm{re}}(z, \bar{z}) := \sum_{\mathcal{O} \in \mathcal{S}_+} c_{\mathcal{O}} g_{\mathcal{O}}^{0,0}(z, \bar{z})$, which is also holomorphic on $D_0 \times D_0$ by Lemma 8 (since $\lvert c_{\mathcal{O}}\rvert \le \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\overline{\tilde{\lambda}_{\sigma\sigma\mathcal{O}}}\rvert$).

Each of the four identities asserts that a function $h(z, \bar{z})$ holomorphic on the interior of $D_0 \times D_0$ vanishes on the Euclidean slice $\{(z, z^*) : z \in D_0\}$. Writing $z = 1/2 + x + iy$, $\bar{z} = 1/2 + x - iy$ ($x, y \in \mathbb{R}$), we have $\partial_z h = \frac{1}{2}(\partial_x - i\partial_y) h(z, z^*) = 0$ and $\partial_{\bar{z}} h = \frac{1}{2}(\partial_x + i\partial_y) h(z, z^*) = 0$, and inductively every $\partial_z^a \partial_{\bar{z}}^b h(1/2, 1/2) = 0$. Therefore each identity holds on all of the interior of $D_0 \times D_0$ as an equality of holomorphic functions of $(t, w)$:
- For $H_1 = (4v)^{\Delta_\sigma} G_{\sigma\sigma\sigma\sigma}$, $H_2 = (4v)^{\Delta_\varepsilon} G_{\varepsilon\varepsilon\varepsilon\varepsilon}$, and $H_3 = (4v)^{\bar{\Delta}} G_{\sigma\varepsilon\sigma\varepsilon}$, we have $H_i(t, b) = H_i(-t, b)$, so $[t^m b^k] H_i = 0$ for every odd $m$.
- For $A(t, b) = (4v)^{\bar{\Delta}} G_{\sigma\sigma\varepsilon\varepsilon}^{\mathrm{re}}$ and $B(t, b) = (4v)^{\bar{\Delta}} \widetilde{G}_{\varepsilon\sigma\sigma\varepsilon}$, we have $A(t, b) = B(-t, b)$, so $[t^m b^k] A = (-1)^m [t^m b^k] B$, i.e. $[t^m b^k](A + B) = 0$ for odd $m$ and $[t^m b^k](A - B) = 0$ for even $m$.

Extracting $[t^m b^k]$ term by term via Lemma 8 yields (3.13). (Compared with [KPS14, Eq. (3.10)], the factor $(-1)^{\ell_{\mathcal{O}}}$ appears on the $\sigma\varepsilon\sigma\varepsilon$ equation rather than the $\varepsilon\sigma\sigma\varepsilon$ equation because [KPS14, Eq. (4.6)] uses a block normalization carrying a leading factor $(-1)^\ell$ (together with $\lambda_{\sigma\varepsilon\mathcal{O}} = (-1)^\ell \lambda_{\varepsilon\sigma\mathcal{O}}$), whereas our blocks follow [HOR13, Eq. (2.2) and fn. 6] with $g \sim +z^\Delta$ and $p_{\mathcal{O}} \ge 0$.) $\square$

---

## 4. The $(t, b)$ Polynomial Map and Mixed Radial Averaging Lemma

Fix an odd derivative order $\Lambda \ge 3$ and put $K := (\Lambda - 1)/2 = \lfloor \Lambda/2 \rfloor$ and $n_{\max} := (\Lambda + 1)/2$. Define the index sets
$$
\mathcal{I}_\Lambda := \{(m, k) \in \mathbb{Z}_{\ge 0}^2 : m + 2k \le \Lambda\}, \qquad
\mathcal{I}_\Lambda^{\mathrm{odd}} := \{(m, k) \in \mathcal{I}_\Lambda : m \text{ odd}\}, \qquad
\mathcal{I}_\Lambda^{\mathrm{even}} := \{(m, k) \in \mathcal{I}_\Lambda : m \text{ even}\}.
$$
For each $k \in \{0, \dots, K\}$, $\Lambda - 2k = 2(K - k) + 1$, so there are $K - k + 1$ odd values and $K - k + 1$ even values of $m$; hence $\lvert \mathcal{I}_\Lambda^{\mathrm{odd}}\rvert = \lvert \mathcal{I}_\Lambda^{\mathrm{even}}\rvert = \frac{1}{2} n_{\max}(n_{\max} + 1) =: n_{\mathrm{odd}}$ and $\lvert \mathcal{I}_\Lambda\rvert = n_{\max}(n_{\max} + 1)$ (for $\Lambda = 11$: $n_{\mathrm{odd}} = 21$, $\lvert \mathcal{I}_{11}\rvert = 42$, $5 n_{\mathrm{odd}} = 105$; for $\Lambda = 15$: $n_{\mathrm{odd}} = 36$, $\lvert \mathcal{I}_{15}\rvert = 72$, $5 n_{\mathrm{odd}} = 180$; for $\Lambda = 19$: $n_{\mathrm{odd}} = 55$, $\lvert \mathcal{I}_{19}\rvert = 110$; for $\Lambda = 23$: $n_{\mathrm{odd}} = 78$, $\lvert \mathcal{I}_{23}\rvert = 156$).

Differentiating $\log \rho(z) = \log z - 2\log(1 + \sqrt{1 - z})$ for $z$ near $1/2$ gives
$$
\frac{d}{dz}\log\rho(z) = \frac{1}{z} + \frac{1}{(1 + \sqrt{1-z})\sqrt{1-z}}
= \frac{\sqrt{1-z} + (1 - z) + z}{z\sqrt{1-z}(1 + \sqrt{1-z})}
= \frac{1}{z\sqrt{1 - z}}.
$$
Setting $z = \frac{1}{2} + s$ gives $\ell'(s) := \frac{d}{ds}\ell_{\mathrm{rad}}(\frac{1}{2} + s) = \frac{2\sqrt{2}}{(1 + 2s)\sqrt{1 - 2s}}$. Using $(1 + 2s)^{-1} = \sum_{i \ge 0} (-2)^i s^i$ and $(1 - 2s)^{-1/2} = \sum_{i \ge 0} a_{2, i} s^i$ with $a_{2, 0} = 1$, $a_{2, i} = a_{2, i-1} \frac{2i - 1}{i}$ (since $\binom{-1/2}{i}(-2)^i = \frac{1}{i!}\prod_{r=1}^i (2r - 1)$), integrating from $0$ to $s$, and substituting $s = t/2$ gives $\ell_t(t) := \ell_{\mathrm{rad}}(\frac{1+t}{2}) = \sum_{p=1}^\infty \ell_p t^p$ with
$$
\ell_p = \frac{2\sqrt{2}}{p\, 2^p} \sum_{j=0}^{p-1} (-2)^j a_{2, p-1-j} \qquad (p \ge 1).
\tag{4.1}
$$
Since $z = \frac{1 + (t + w)}{2}$ and $\bar{z} = \frac{1 + (t - w)}{2}$, we have $L_+(t, b) = \sum_{p \ge 1} \ell_p \sum_{k=0}^{\lfloor p/2\rfloor} \binom{p}{2k} t^{p-2k} b^k$ and $L_- = w \widetilde{L}_-(t, b)$ with $\widetilde{L}_-(t, b) = \sum_{p \ge 1} \ell_p \sum_{k=0}^{\lfloor (p-1)/2\rfloor} \binom{p}{2k+1} t^{p-2k-1} b^k$. Thus $L_-^2 = b \widetilde{L}_-(t, b)^2$ has weighted degree $\ge 2$ (assigning weight $1$ to $t$ and weight $2$ to $b$), and $H(t, b) := \cosh L_- - 1 = \sum_{r=1}^\infty \frac{(L_-^2)^r}{(2r)!}$ also has weighted degree $\ge 2$, while $L_+$ has weighted degree $\ge 1$.

For every integer $j \ge 0$, write $J := j(j + 1)$. The Legendre polynomial satisfies the terminating hypergeometric expansion (verified directly by checking that $y(H) = \sum_{q=0}^j \Pi_q(J) H^q$ obeys $((1+H)^2 - 1) y'' + 2(1+H) y' - J y = 0$, i.e. $2q^2 \Pi_q = (J - (q-1)q)\Pi_{q-1}$, with $\Pi_0 = 1$):
$$
P_j(1 + H) = \sum_{q=0}^j \Pi_q(J)\, H^q = \sum_{q=0}^\infty \Pi_q(J)\, H^q,
\qquad
\Pi_q(J) := \frac{1}{2^q (q!)^2} \prod_{r=0}^{q-1} \bigl(J - r(r + 1)\bigr),
\tag{4.2}
$$
since $\Pi_q(j(j+1)) = 0$ for all $q > j$. (Check: $H(H+2) y'' + 2(H+1) y' - J y$ has $[H^{q-1}]$ coefficient $2q(q-1)\Pi_q + 2q\Pi_q + [(q-1)(q-2) + 2(q-1) - J]\Pi_{q-1} = 2q^2 \Pi_q - (J - q(q-1))\Pi_{q-1} = 0$, and the unique polynomial solution of Legendre's ODE with $y(0) = 1$ is $P_j(1 + H)$.)

For $\alpha \in \mathbb{R}$, set $\log(4v) = \log(1 + u_v) = \sum_{r=1}^\infty \frac{(-1)^{r-1}}{r} u_v^r$ with $u_v := -2t + t^2 - b$ (weighted degree $\ge 1$), so $(4v)^\alpha = \sum_{p=0}^\infty \alpha^p \frac{(\log 4v)^p}{p!}$. Given a functional vector $y = (y_{m,k})$ indexed by $\mathcal{I}_\Lambda^{\mathrm{odd}}$ (or $\mathcal{I}_\Lambda^{\mathrm{even}}$), define the dual $(t, b)$-array $W(\alpha) = (W_{m,k}(\alpha))_{(m,k) \in \mathcal{I}_\Lambda}$ by
$$
W_{m_2, k_2}(\alpha) := \sum_{\substack{(m, k) \in \mathcal{I}_\Lambda^{\mathrm{odd/even}} \\ m \ge m_2,\; k \ge k_2}} y_{m, k}\, [t^{m - m_2} b^{k - k_2}]\bigl((4v)^\alpha\bigr),
\tag{4.3}
$$
so that for every symmetric holomorphic function $g$ near $(1/2, 1/2)$, $\sum_{(m,k)} y_{m,k} [t^m b^k]((4v)^\alpha g) = \langle W(\alpha), g\rangle := \sum_{(m,k) \in \mathcal{I}_\Lambda} W_{m,k}(\alpha)\, [t^m b^k] g$. Note that for $\alpha = \alpha_0 + h_\alpha x$, $(4v)^{\alpha_0 + h_\alpha x} = (4v)^{\alpha_0} \sum_{p=0}^\Lambda h_\alpha^p x^p \frac{(\log 4v)^p}{p!} + O_{\mathrm{wt}}(\Lambda + 1)$ (since $\log 4v$ has weighted degree $\ge 1$), so $W(\alpha_0 + h_\alpha x) = \sum_{p=0}^\Lambda W^{(p)} x^p$ is an *exact* polynomial of degree at most $\Lambda$ in $x$.

**Lemma 10 (Exact $(E, J)$ polynomial map and mixed radial averaging lemma).**
*Let $\Lambda \ge 3$ be odd and $X_0 \ge 2$ be an integer. For every $(m, k) \in \mathcal{I}_\Lambda$, every $\alpha \in \mathbb{R}$, every real $E \ge 0$, and every integer $j \ge 0$ with $J = j(j+1)$,*
$$
[t^m b^k]\bigl(r_*^{-E} \Phi_{E, j}\bigr) = \sum_{\substack{e, q \ge 0 \\ e + 2q \le \Lambda}} E^e \Pi_q(J)\, [t^m b^k]\!\left(\frac{L_+^e}{e!} H^q\right).
\tag{4.4}
$$
*Given any dual array $W(\alpha)$ as in (4.3), define $Q_W(\alpha; E, J) := \langle W(\alpha), r_*^{-E}\Phi_{E, j}\rangle$. Writing $\Pi_q(u E^2) = E^{2q} \sum_{i=0}^q \pi_{q, i} u^i E^{-2(q-i)}$ (where $\pi_{0,0} = 1$ and $\pi_{q, i}$ obeys $\pi_{q, i} = \frac{1}{2q^2}(\pi_{q-1, i-1} - (q-1)q\,\pi_{q-1, i})$ with $\pi_{q-1, -1} := \pi_{q-1, q} := 0$), for every $E > 0$ with $\omega := X_0 / E$ and $u := J / E^2$ (here $u$ denotes the compactified spin variable, distinct from the cross-ratio $z\bar{z}$) we have the exact polynomial identity*
$$
E^{-\Lambda} Q_W(\alpha; E, J)
= T_{W, X_0}(\omega, u; \alpha)
:= \sum_{e + 2q \le \Lambda} \left\langle W(\alpha), \frac{L_+^e}{e!} H^q\right\rangle \sum_{i=0}^q \pi_{q, i}\, u^i \left(\frac{\omega}{X_0}\right)^{\Lambda - e - 2i}.
\tag{4.5}
$$
*Now suppose $y_1, y_2, y_3, y_4 \in \mathbb{R}^{\mathcal{I}_\Lambda^{\mathrm{odd}}}$ and $y_5 \in \mathbb{R}^{\mathcal{I}_\Lambda^{\mathrm{even}}}$ have dual arrays $W_1(\Delta_\sigma)$, $W_2(\Delta_\varepsilon)$, $W_3(\bar{\Delta})$, $W_4(\bar{\Delta})$, $W_5(\bar{\Delta})$, and set $W_{45}^+ := \frac{1}{2}(W_4 + W_5)$, $W_{45}^- := W_4 - W_5$, and $W_-^{\pm} := W_{45}^- \pm W_3$.*
1. *(Single-correlator tail.) If $T_{W_1, X_0}(\omega, u; \alpha) > 0$ for all $(\omega, u) \in [0, 1]^2$, then $\langle W_1(\alpha), g_{\mathcal{O}}^{0,0}\rangle > 0$ for every primary $\mathcal{O}$ in Lemma 7(2) with $\Delta_{\mathcal{O}} \ge X_0$ (in particular, every even-spin primary with $\ell_{\mathcal{O}} \ge X_0 - 1$).*
2. *(Mixed $\mathcal{S}_+$ tail.) If the real symmetric $2 \times 2$ matrix*
   $$
   \mathcal{T}_+(\omega, u; \Delta_\sigma, \Delta_\varepsilon)
   := \begin{pmatrix} T_{W_1, X_0}(\omega, u; \Delta_\sigma) & T_{W_{45}^+, X_0}(\omega, u; \bar{\Delta}) \\ T_{W_{45}^+, X_0}(\omega, u; \bar{\Delta}) & T_{W_2, X_0}(\omega, u; \Delta_\varepsilon) \end{pmatrix}
   $$
   *is strictly positive definite for all $(\omega, u) \in [0, 1]^2$, then for every $\mathcal{O} \in \mathcal{S}_+$ with $\Delta_{\mathcal{O}} \ge X_0$ (in particular, every $\ell_{\mathcal{O}} \ge X_0 - 1$), the matrix*
   $$
   M_+(\mathcal{O}) := \begin{pmatrix} \langle W_1(\Delta_\sigma), g_{\mathcal{O}}^{0,0}\rangle & \langle W_{45}^+(\bar{\Delta}), g_{\mathcal{O}}^{0,0}\rangle \\ \langle W_{45}^+(\bar{\Delta}), g_{\mathcal{O}}^{0,0}\rangle & \langle W_2(\Delta_\varepsilon), g_{\mathcal{O}}^{0,0}\rangle \end{pmatrix}
   $$
   *is strictly positive definite, and $\operatorname{Tr}(L_{\mathcal{O}} M_+(\mathcal{O})) \ge 0$.*
3. *(Mixed $\mathcal{S}_-$ tail.) If both $T_{W_-^+, X_0}(\omega, u; \bar{\Delta}) > 0$ and $T_{W_-^-, X_0}(\omega, u; \bar{\Delta}) > 0$ for all $(\omega, u) \in [0, 1]^2$, then for every $\mathcal{O} \in \mathcal{S}_-$ with $\Delta_{\mathcal{O}} \ge X_0$ (in particular, every $\ell_{\mathcal{O}} \ge X_0 - 1$, even or odd),*
   $$
   V_-(\mathcal{O}) := \langle W_{45}^-(\bar{\Delta}), \tilde{g}_{\mathcal{O}}\rangle + \langle W_3(\bar{\Delta}), (-1)^{\ell_{\mathcal{O}}} g_{\mathcal{O}}^{\delta, \delta}\rangle > 0.
   $$

*Proof.* Since $L_+$ has weighted degree $\ge 1$ and $H$ has weighted degree $\ge 2$, $L_+^e H^q$ has weighted degree $\ge e + 2q$, so terms with $e + 2q > \Lambda$ do not contribute to $[t^m b^k]$ for $(m, k) \in \mathcal{I}_\Lambda$. Expanding $r_*^{-E}\Phi_{E, j} = \exp(E L_+) P_j(1 + H)$ via (4.2) gives (4.4). Multiplying by $E^{-\Lambda}$ and noting $E^{e + 2q - 2(q - i) - \Lambda} = E^{-(\Lambda - e - 2i)} = (\omega / X_0)^{\Lambda - e - 2i}$ with $\Lambda - e - 2i \ge \Lambda - e - 2q \ge 0$ gives (4.5).

Now let $\mathcal{O}$ be any non-identity primary with $\Delta_{\mathcal{O}} \ge X_0 \ge 2$ (if $\ell_{\mathcal{O}} \ge X_0 - 1$, then $\ell_{\mathcal{O}} \ge 1$, so Lemma 4(2) gives $\Delta_{\mathcal{O}} \ge \ell_{\mathcal{O}} + 1 \ge X_0$; in our certificates $X_0 \ge 6$). For every $(k, j)$ with $k \ge 0$ and $0 \le j \le \ell_{\mathcal{O}} + k$, set $E := \Delta_{\mathcal{O}} + k \ge X_0 > 0$ and $J := j(j+1) \ge 0$. Then $\omega = X_0 / E \in (0, 1] \subset [0, 1]$. By Lemma 4, $\ell_{\mathcal{O}} \le \Delta_{\mathcal{O}} - 1/2$, so $j \le E - 1/2$ and hence
$$
0 \le J = j(j + 1) \le \left(E - \frac{1}{2}\right)\left(E + \frac{1}{2}\right) = E^2 - \frac{1}{4} < E^2,
$$
so $u = J / E^2 \in [0, 1) \subset [0, 1]$.

By Lemma 8, we may apply $\langle W, \cdot\rangle$ term by term to (3.6)–(3.8). For (1),
$$
\langle W_1(\alpha), g_{\mathcal{O}}^{0,0}\rangle = (4r_*)^{\Delta_{\mathcal{O}}} \sum_{k, j} B_{k, j}^{\mathcal{O}, 0} r_*^k E^\Lambda T_{W_1, X_0}(X_0/E, J/E^2; \alpha) > 0,
$$
since every term is nonnegative and the $(k, j) = (0, \ell_{\mathcal{O}})$ term has $B_{0, \ell_{\mathcal{O}}}^{\mathcal{O}, 0} = 1 > 0$. For (2), for every nonzero $v \in \mathbb{R}^2$, $v^T M_+(\mathcal{O}) v = (4r_*)^{\Delta_{\mathcal{O}}} \sum_{k, j} B_{k, j}^{\mathcal{O}, 0} r_*^k E^\Lambda v^T \mathcal{T}_+(X_0/E, J/E^2; \Delta_\sigma, \Delta_\varepsilon) v > 0$ by the same argument; and since $L_{\mathcal{O}} = u_{\mathcal{O}} u_{\mathcal{O}}^T + v_{\mathcal{O}} v_{\mathcal{O}}^T$, $\operatorname{Tr}(L_{\mathcal{O}} M_+(\mathcal{O})) = u_{\mathcal{O}}^T M_+(\mathcal{O}) u_{\mathcal{O}} + v_{\mathcal{O}}^T M_+(\mathcal{O}) v_{\mathcal{O}} \ge 0$. For (3), using $(-1)^{\ell_{\mathcal{O}}} g_{\mathcal{O}}^{\delta, \delta} = 4^{\Delta_{\mathcal{O}}} \sum_{k, j} (-1)^j B_{k, j}^{\mathcal{O}} \Phi_{\Delta_{\mathcal{O}} + k, j}$,
$$
V_-(\mathcal{O}) = (4r_*)^{\Delta_{\mathcal{O}}} \sum_{k, j} B_{k, j}^{\mathcal{O}} r_*^k E^\Lambda T_{W_-^{(-1)^j}, X_0}(X_0/E, J/E^2; \bar{\Delta}) > 0,
$$
since $W_{45}^- + (-1)^j W_3$ equals $W_-^+$ for even $j$ and $W_-^-$ for odd $j$, $B_{k, j}^{\mathcal{O}} \ge 0$, and $B_{0, \ell_{\mathcal{O}}}^{\mathcal{O}} = 1$. $\square$

---

## 5. Diagonal Volterra Recurrence, Tail Bounds, and Transverse Casimir Recursion

To evaluate the remaining finitely many spins $0 \le \ell \le X_0 - 2$ and bounded dimensions $\Delta \in [\Delta_{\min}(\ell), X_0]$ with rigorous error bounds, we compute the diagonal series $g(z, z)$ via an exact $O(N)$ Volterra recurrence in $r$ and reconstruct all transverse $(t, b)$ derivatives via the quadratic Casimir PDE.

### 5.1. From the Casimir PDEs to the Volterra operator identity

For $g_{\mathcal{O}}^{\delta, \delta}$ (and $g_{\mathcal{O}}^{0,0}$ as the special case $\delta = 0$), we have $\Delta_{12} = \Delta_{34} = \delta$, so in [HOR13, Sec. 2, Eqs. (2.3)–(2.7)] at $d = 3$ ($\varepsilon_{\mathrm{HOR}} = 1/2$), the parameters are $a = -\delta/2$, $b_{\mathrm{HOR}} = \delta/2$, $S := a + b_{\mathrm{HOR}} = 0$, and $P := 2 a b_{\mathrm{HOR}} = -s/2$, where throughout Section 5 we write $s := \delta^2 \ge 0$. The Casimir eigenvalues [HOR13, Eq. (2.4)] are
$$
c_2 = \frac{1}{2}\bigl(\Delta(\Delta - 3) + \ell(\ell + 1)\bigr), \qquad c_4 = \ell(\ell + 1)(\Delta - 1)(\Delta - 2),
\tag{5.1}
$$
and the operators [HOR13, Eqs. (2.5)–(2.7)] are
$$
\Delta_2 = \mathcal{D}_z + \mathcal{D}_{\bar{z}} + \frac{z\bar{z}}{z - \bar{z}}\bigl((1 - z)\partial_z - (1 - \bar{z})\partial_{\bar{z}}\bigr),
\qquad
\Delta_4 = \frac{z\bar{z}}{z - \bar{z}}(\mathcal{D}_z - \mathcal{D}_{\bar{z}})\frac{z - \bar{z}}{z\bar{z}}(\mathcal{D}_z - \mathcal{D}_{\bar{z}}),
\tag{5.2}
$$
with $\mathcal{D}_z = z^2(1 - z)\partial_z^2 - z^2 \partial_z - \frac{P}{2} z$. Define the fourth-order diagonal operator [HOR13, Eqs. (2.13a), (2.14), (2.16) at $\varepsilon_{\mathrm{HOR}} = 1/2, S = 0$]:
$$
D_z^{(4, 3)} := (z - 1)^3 z^4 \partial_z^4 + (z - 1)^2 p_3(z) z^3 \partial_z^3 + (z - 1) p_2(z) z^2 \partial_z^2 + p_1(z) z \partial_z + p_0(z),
\tag{5.3}
$$
where
$$
\begin{aligned}
p_3(z) &= 6z, \\
p_2(z) &= \left(2P + \frac{27}{4}\right) z^2 + 2(c_2 - P) z - 2 c_2, \\
p_1(z) &= \left(2P + \frac{3}{4}\right) z^3 + (-2P + 4 c_2) z - 4 c_2, \\
p_0(z) &= -\frac{P}{2} z^3 + \left(\frac{c_2}{2} - P\right) z^2 + (c_4 - 4 c_2 + 2P) z - c_4 + 4 c_2.
\end{aligned}
\tag{5.4}
$$
Also define the quartic indicial polynomial
$$
A(x) := (x - \Delta)(x + \Delta - 3)(x - \ell - 2)(x + \ell - 1).
\tag{5.5}
$$

**Lemma 11 (Diagonal ODE and exact HOR-to-Volterra operator identity).**
1. *Let $F(z, \bar{z})$ be symmetric and holomorphic in an open neighborhood of $(z_0, z_0)$ for every $z_0 \in (0, 1)$, and suppose $\Delta_2 F = c_2 F$ and $\Delta_4 F = c_4 F$ (for $z \neq \bar{z}$). Then $f(z) := F(z, z)$ satisfies $D_z^{(4, 3)} f(z) = 0$ for all $z \in (0, 1)$.*
2. *Under $z = 4r/(1 + r)^2$ ($r \in (0, 1)$) with $P = -s/2$ and $c_2, c_4$ as in (5.1), for all $x, \Delta, \ell, s \in \mathbb{R}$,*
   $$
   D_z^{(4, 3)}\!\left(\frac{r^x}{1 - r^2}\right) = -\frac{r^x}{(1 + r)^4}\, V(r; x),
   \tag{5.6}
   $$
   *where*
   $$
   V(r; x) := A(x) - A(x + 1) r^2 + 4s(x - 1)^2 r - \frac{8s(x - 1) r^2 \bigl(x(1 + r) - r\bigr)}{(1 + r)^2}.
   \tag{5.7}
   $$

*Proof.*
(1) Write $z = \zeta + \xi$, $\bar{z} = \zeta - \xi$ near $\zeta \in (0, 1)$ (so $\partial_z = \frac{1}{2}(\partial_\zeta + \partial_\xi)$, $\partial_{\bar{z}} = \frac{1}{2}(\partial_\zeta - \partial_\xi)$). Since $F$ is symmetric and holomorphic, $F(\zeta + \xi, \zeta - \xi) = f(\zeta) + \xi^2 g(\zeta) + O(\xi^4)$ with $f, g$ holomorphic on $(0, 1)$. For any even-in-$\xi$ holomorphic function $U(\zeta, \xi) = u(\zeta) + \xi^2 v(\zeta) + O(\xi^4)$, expanding $\phi(\zeta \pm \xi) = \phi_0 \pm \phi_1 \xi + O(\xi^2)$ ($\phi_0 = \zeta^2(1-\zeta)$, $\phi_1 = 2\zeta - 3\zeta^2$), $\psi(\zeta \pm \xi) = \psi_0 \pm \psi_1 \xi + O(\xi^2)$ ($\psi_0 = -\zeta^2$, $\psi_1 = -2\zeta$), and $\chi(\zeta \pm \xi) = -\frac{P}{2}\zeta \mp \frac{P}{2}\xi$, and noting $(\partial_\zeta \pm \partial_\xi)^2 U / 4 = \frac{1}{4}(u'' + 2v) \pm \xi v' + O(\xi^2)$ (the $O(\xi^4)$ term contributes $O(\xi^2)$ to $\partial_\xi^2 U$ and $O(\xi^3)$ to $\partial_\zeta \partial_\xi U$, hence $O(\xi^3)$ to the odd function $(\mathcal{D}_z - \mathcal{D}_{\bar{z}}) U$), we obtain $(\mathcal{D}_z - \mathcal{D}_{\bar{z}}) U = \xi A_1[u, v] + O(\xi^3)$ with
$$
A_1[u, v] = \frac{\phi_1}{2} u'' + \psi_1 u' - P u + 2\phi_0 v' + (\phi_1 + 2\psi_0) v.
$$
Taking $\xi \to 0$ in $\Delta_2 F = c_2 F$ gives $\frac{1}{2}\zeta^2(1-\zeta) f'' - \frac{3}{2}\zeta^2 f' - P\zeta f + 2\zeta^2(1-\zeta) g = c_2 f$, solving uniquely for $g = \bigl[(c_2 + P\zeta) f + \frac{3}{2}\zeta^2 f' - \frac{1}{2}\zeta^2(1-\zeta) f''\bigr] / \bigl(2\zeta^2(1-\zeta)\bigr)$. Next, $\frac{z - \bar{z}}{z\bar{z}}(\mathcal{D}_z - \mathcal{D}_{\bar{z}}) F = \frac{2\xi}{\zeta^2 - \xi^2}(\xi A_1[f, g] + O(\xi^3)) = \xi^2 B_2(\zeta) + O(\xi^4)$ with $B_2 = 2 A_1[f, g] / \zeta^2$. Applying $\frac{\zeta^2 - \xi^2}{2\xi}(\mathcal{D}_z - \mathcal{D}_{\bar{z}})$ and letting $\xi \to 0$ yields $(\Delta_4 F)\rvert_{\xi=0} = \frac{\zeta^2}{2} A_1[0, B_2]$. The exact rational-function identity $(1 - \zeta)\bigl(\frac{\zeta^2}{2} A_1[0, B_2] - c_4 f\bigr) = D_\zeta^{(4, 3)} f$ (equality of the coefficients of $f, f', f'', f''', f^{(4)}$ in $\mathbb{Q}(\zeta, P, c_2, c_4)$) is verified identically in exact multivariate polynomial arithmetic (`flint.fmpq_mpoly_ctx`) by `verify.py` Stage 1c (and matches [HOR13, Eq. (2.16)] at $\varepsilon_{\mathrm{HOR}} = 1/2, S = 0$). Since $\Delta_4 F = c_4 F$, $D_\zeta^{(4, 3)} f(\zeta) = 0$.

(2) From $z = 4r/(1 + r)^2$, we have $\frac{dz}{dr} = \frac{4(1 - r)}{(1 + r)^3}$, so the Euler operator $\theta_z := z\partial_z$ equals $\frac{1 + r}{1 - r} r\partial_r$, and $z - 1 = -\frac{(1 - r)^2}{(1 + r)^2}$. Using the standard falling-factorial identities $z^m \partial_z^m = \theta_z(\theta_z - 1)\cdots(\theta_z - m + 1)$ for $m = 1, 2, 3, 4$, both sides of (5.6) have the form $r^x$ times a rational function of $r$ with denominator $(1 - r)^a (1 + r)^b$ and numerator in $\mathbb{Q}[r, x, \Delta, \ell, s]$. Specifically, on $r^x N / ((1-r)^a (1+r)^b)$,
$$
\theta_z\!\left(\frac{r^x N}{(1-r)^a(1+r)^b}\right)
= r^x \frac{(x N + r \partial_r N)(1-r)(1+r) + a r N (1+r) - b r N (1-r)}{(1-r)^{a+2}(1+r)^b}.
$$
Stage 1d of `verify.py` computes $D_z^{(4, 3)}(r^x / (1 - r^2)) = r^x N_D / ((1-r)^{a_D}(1+r)^{b_D})$ exactly in $\mathbb{Q}[r, x, \Delta, \ell, s]$ and checks the exact polynomial equality $N_D (1 + r)^6 = -V_{\mathrm{num}} (1 - r)^{a_D} (1 + r)^{b_D}$, where $V_{\mathrm{num}} := (1 + r)^2 V(r; x) \in \mathbb{Q}[r, x, \Delta, \ell, s]$. Dividing by $(1 - r)^{a_D}(1 + r)^{b_D + 6} \neq 0$ (for $r \in (0, 1)$) proves (5.6). $\square$

### 5.2. The $O(N)$ Volterra recurrence and uniqueness

**Proposition 12 (Diagonal Volterra recurrence and pole-cleared base cases).**
*Let $\mathcal{O}$ be a non-identity primary of dimension $\Delta$ and spin $\ell$ (twist $\tau = \Delta - \ell$) appearing in Lemma 7(1) (with $s = \delta^2 > 0$, so $\tau > 1$ if $\ell \ge 1$ by Lemma 6, and assume $\Delta > 1/2$ if $\ell = 0$) or in Lemma 7(2) (with $s = 0$, $\ell$ even, and $\Delta > 1/2$ if $\ell = 0$ by Lemma 5). Define $v_n \in \mathbb{R}$ ($n \ge 0$) by*
$$
(1 - r^2) \sum_{k=0}^\infty \left(\sum_{j=0}^{\ell + k} B_{k, j}^{\mathcal{O}}\right) r^k = \sum_{n=0}^\infty v_n r^n \qquad (\lvert r\rvert < 1),
\tag{5.8}
$$
*(using $B_{k, j}^{\mathcal{O}, 0}$ when $s = 0$). Then $\sum_{n=0}^\infty v_n r^n$ converges absolutely for $\lvert r\rvert < 1$, and for all $r \in (0, 1)$ with $z = 4r/(1 + r)^2$,*
$$
\tilde{g}_{\mathcal{O}}(r, 1) = \frac{(4r)^\Delta}{1 - r^2} \sum_{n=0}^\infty v_n r^n,
\qquad
g_{\mathcal{O}}^{\delta, \delta}(r, 1) = \frac{(4r)^\Delta}{1 - r^2} \sum_{n=0}^\infty (-1)^n v_n r^n
\tag{5.9}
$$
*(and $g_{\mathcal{O}}^{0,0}(r, 1) = \frac{(4r)^\Delta}{1 - r^2}\sum_{m=0}^\infty v_{2m} r^{2m}$ when $s = 0$). Moreover, $v_0 = 1$,*
$$
v_1 = \begin{cases}
2s / \Delta, & \ell = 0, \\
\dfrac{2s(\Delta - 1)}{(\tau - 1)(\Delta + \ell)}, & \ell \ge 1,\; s > 0, \\
0, & s = 0,
\end{cases}
\tag{5.10}
$$
*and for every $n \ge 2$, $A(\Delta + n) > 0$ and $v_n$ is uniquely determined by*
$$
A(\Delta + n) v_n = A(\Delta + n - 1) v_{n-2} + 4s(\Delta + n - 2)\left[(\Delta + n - 2) v_{n-1} + 2 \sum_{k=0}^{n-2} (\Delta + k - 1) v_k\right].
\tag{5.11}
$$
*In particular, $v_n$ depends only on $(\Delta, \ell, s)$ (not on the specific CFT or operator $\mathcal{O}$). Furthermore:*
- *For $\ell = 0$ and $\Delta > 1/2$, the cleared sequence $w_n := (2\Delta - 1) v_n$ satisfies $w_0 = 2\Delta - 1$, $w_1 = \frac{2s(2\Delta - 1)}{\Delta}$, $w_2 = \frac{(\Delta - 1 + 2s)^2}{\Delta + 1}$, and (5.11) for all $n \ge 3$ (extending smoothly to $\Delta = 1/2$, since $A(\Delta + n) > 0$ for all $n \ge 3$ and $\Delta \ge 1/2$).*
- *For $\ell \ge 1$ and $\tau > 1$, the cleared sequence $\tilde{w}_n := (\tau - 1) v_n$ satisfies $\tilde{w}_0 = \tau - 1$, $\tilde{w}_1 = \frac{2s(\Delta - 1)}{\Delta + \ell}$, and (5.11) for all $n \ge 2$ (extending smoothly to $\tau = 1$, since $A(\Delta + n) > 0$ for all $n \ge 2$ and $\tau \ge 1$).*
- *For $s = 0$, $v_{2m+1} = 0$ for all $m \ge 0$ and $v_{2m} = \frac{A(\Delta + 2m - 1)}{A(\Delta + 2m)} v_{2m - 2}$ for $m \ge 1$, matching the ${}_4F_3$ formula of [RY16, Eq. (3.10)].*

*Proof.* By Lemma 7, $\sum_{k=0}^\infty (\sum_j B_{k, j}^{\mathcal{O}}) r^k < \infty$ for every $r \in (0, 1)$, so this power series has radius of convergence at least $1$; multiplying by $1 - r^2$ preserves radius of convergence $\ge 1$, giving (5.8), $v_0 = B_{0, \ell}^{\mathcal{O}} = 1$, and (5.9) (since $P_j(1) = 1$ and (3.7) gives $g_{\mathcal{O}}^{\delta, \delta}(r, 1) = (4r)^\Delta \sum_{k, j} (-1)^k B_{k, j}^{\mathcal{O}} r^k$). Put $u_n := (-1)^n v_n$.

By (C4)(3) and Lemma 8, $g_{\mathcal{O}}^{\delta, \delta}(z, \bar{z})$ is symmetric and holomorphic on a polydisc around each $(z_0, z_0)$ ($z_0 \in (0, 1)$), and its Casimir PDEs $\Delta_2 g_{\mathcal{O}}^{\delta, \delta} = c_2 g_{\mathcal{O}}^{\delta, \delta}$ and $\Delta_4 g_{\mathcal{O}}^{\delta, \delta} = c_4 g_{\mathcal{O}}^{\delta, \delta}$ extend from the totally real Euclidean slice $\bar{z} = z^*$ ($z \notin \mathbb{R}$) to all $z \neq \bar{z}$ in that polydisc by the identity principle; hence it satisfies the hypotheses of Lemma 11(1) (and at $s = 0$, $g_{\mathcal{O}}^{0,0}$ does likewise), so $D_z^{(4, 3)} g_{\mathcal{O}}^{\delta, \delta}(z(r), z(r)) = 0$ for all $r \in (0, 1)$. Because $\sum_k u_k r^k$ is holomorphic on $\lvert r\rvert < 1$, we may apply $D_z^{(4, 3)}$ term by term on $r \in (0, 1)$; by Lemma 11(2), multiplying by $-4^{-\Delta} r^{-\Delta}(1 + r)^4 \neq 0$ gives $\sum_{k=0}^\infty u_k r^k V(r; \Delta + k) = 0$ for all $r \in (0, 1)$. For $\lvert r\rvert < 1$,
$$
\frac{x(1 + r) - r}{(1 + r)^2} = \frac{x}{1 + r} - \frac{r}{(1 + r)^2}
= \sum_{m=0}^\infty (-1)^m x r^m - \sum_{m=1}^\infty (-1)^{m-1} m r^m
= \sum_{m=0}^\infty (-1)^m (x + m) r^m.
$$
Setting $j = m + 2 \ge 2$, the last term of $V(r; x)$ is $\sum_{j=2}^\infty (-1)^{j-1} 8s(x - 1)(x + j - 2) r^j$. Since $\sum_{k=0}^\infty \lvert u_k\rvert (\Delta + k)^4 r^k < \infty$ and $\sum_{j=2}^\infty j r^j < \infty$ for every $r \in (0, 1)$, the double sum over $(k, j)$ converges absolutely, so we may collect powers of $r$ to obtain a convergent power series on $\lvert r\rvert < 1$ vanishing on $(0, 1)$. Every coefficient $[r^n]$ therefore vanishes. For $n \ge 2$, substituting $x = \Delta + k$ (so $x + j - 2 = \Delta + n - 2$ when $k + j = n$),
$$
A(\Delta + n) u_n - A(\Delta + n - 1) u_{n-2} + 4s(\Delta + n - 2)^2 u_{n-1} + \sum_{k=0}^{n-2} (-1)^{n - k - 1} 8s(\Delta + k - 1)(\Delta + n - 2) u_k = 0.
$$
Substituting $u_k = (-1)^k v_k$ and multiplying by $(-1)^n$ yields (5.11).

Now inspect $A(\Delta + n) = n(2\Delta + n - 3)(\tau + n - 2)(\Delta + \ell + n - 1)$:
- For $n \ge 2$: if $\ell = 0$ and $\Delta > 1/2$, then $2\Delta + n - 3 \ge 2\Delta - 1 > 0$, $\tau + n - 2 = \Delta + n - 2 > 1/2 > 0$, and $\Delta + n - 1 > 3/2 > 0$ (and for $n \ge 3$ and $\Delta \ge 1/2$, $2\Delta + n - 3 \ge 1 > 0$). If $\ell \ge 1$ and $\tau \ge 1$ (so $\Delta \ge \ell + 1 \ge 2$), then $2\Delta + n - 3 \ge 2\ell + 1 \ge 3$, $\tau + n - 2 \ge 1$, and $\Delta + \ell + n - 1 \ge 2\ell + 2 \ge 4$. Hence $A(\Delta + n) > 0$ in all cases.
- For $n = 1$: the $[r^1]$ equation is $A(\Delta + 1) v_1 = 4s(\Delta - 1)^2 v_0$, where $A(\Delta + 1) = 2(\Delta - 1)(\tau - 1)(\Delta + \ell)$.
  - When $s = 0$, $v_1 = 0$ directly from Lemma 7(2) (only even $k$ appear; this also handles $\ell \ge 2, \tau = 1$ and $\ell = 0, \Delta = 1$).
  - When $\ell \ge 1$ and $s > 0$, we have $\tau > 1$ and $\Delta = \tau + \ell > 2$, so $A(\Delta + 1) > 0$; dividing gives $v_1 = \frac{2s(\Delta - 1)}{(\tau - 1)(\Delta + \ell)}$.
  - When $\ell = 0$ and $\Delta \neq 1$, $A(\Delta + 1) = 2(\Delta - 1)^2 \Delta > 0$; dividing gives $v_1 = 2s / \Delta$.
  - When $\ell = 0$ and $\Delta = 1$ (with $s > 0$), $A(2) = 0$, so we extract $v_1$ directly from $\Delta_2 g_{\mathcal{O}}^{\delta, \delta} = c_2(1, 0) g_{\mathcal{O}}^{\delta, \delta}$ at first subleading order (valid for every $\Delta > 1/2$). At $k = 1$, Lemma 7(1) gives $j \in \{0, 1\}$ and $j \equiv 1 \pmod 2$, so only $j = 1$ appears and $B_{1, 1}^{\mathcal{O}} = v_1$. Thus $g_{\mathcal{O}}^{\delta, \delta}(z, \bar{z}) = (4r)^\Delta \bigl[1 - v_1 r \eta + \sum_{k \ge 2, j} (-1)^k B_{k, j}^{\mathcal{O}} r^k P_j(\eta)\bigr]$. For small real $z, \bar{z}$ with $0 < \bar{z} < z < 1/4$ (set $z = \lambda \zeta_1$, $\bar{z} = \lambda \zeta_2$ with fixed $0 < \zeta_2 < \zeta_1 < 1$ and $\lambda \to 0^+$), we have $4\rho(z) = z(1 + \frac{z}{2} + O(z^2))$ and $r\eta = \frac{\rho(z) + \rho(\bar{z})}{2} = \frac{z + \bar{z}}{8} + O(\lambda^2)$. For $k \ge 2$ and $0 \le j \le k$ with $j \equiv k \pmod 2$, the exponents $(k \pm (2a - j))/2$ ($0 \le a \le j$) are nonnegative integers summing to $k$, so $\sum_{a=0}^j c_a c_{j-a} \rho(z)^{(k+2a-j)/2}\rho(\bar{z})^{(k-2a+j)/2}$ is a symmetric homogeneous polynomial of degree $k$ in $(\rho(z), \rho(\bar{z}))$ bounded by $R^k$ whenever $\lvert \rho(z)\rvert, \lvert \rho(\bar{z})\rvert \le R$. On $\{\lvert z\rvert < 1/4\}^2$ we have $\operatorname{Re}\sqrt{1 - z} > 0$, hence $\lvert 1 + \sqrt{1 - z}\rvert \ge 1 + \operatorname{Re}\sqrt{1 - z} > 1$ and $\lvert \rho(z)\rvert < 1/4 < 1/2$, so by the Weierstrass $M$-test and Lemma 7(1) the series $\sum_{k \ge 2, j} (-1)^k B_{k, j}^{\mathcal{O}} \sum_{a=0}^j c_a c_{j-a} \rho(z)^{(k+2a-j)/2}\rho(\bar{z})^{(k-2a+j)/2}$ defines a symmetric holomorphic function of $(z, \bar{z})$ vanishing to order $\ge 2$ at $(0, 0)$. Likewise, since $\operatorname{Re}\bigl((1 + \sqrt{1 - z})/2\bigr) > 1/2 > 0$, the principal power $(4\rho(z)/z)^{\Delta/2} = \bigl((1 + \sqrt{1 - z})/2\bigr)^{-\Delta} = 1 + \frac{\Delta}{4} z + O(z^2)$ is holomorphic on $\{\lvert z\rvert < 1/4\}$. On the connected open domain $\Omega_+ := \{z \in \mathbb{C} : \lvert z\rvert < 1/4,\; \operatorname{Re} z > 0\}^2 \setminus \{z = \bar{z}\}$ (a convex domain minus a complex hyperplane, on which $\Delta_2 g_{\mathcal{O}}^{\delta, \delta} = c_2 g_{\mathcal{O}}^{\delta, \delta}$ extends from the totally real Euclidean slice $\bar{z} = z^*$ with $z \notin \mathbb{R}$ by the identity principle), writing $F_0(z, \bar{z}) := z^{\Delta/2}\bar{z}^{\Delta/2}$ (principal branches on $\{\operatorname{Re} z > 0\}$, so $F_0(z, z^*)\lvert (1 + \sqrt{1-z})/2\rvert^{-2\Delta} = (4r)^\Delta$) and $\alpha := \frac{\Delta}{4} - \frac{v_1}{8}$ gives $g_{\mathcal{O}}^{\delta, \delta}(z, \bar{z}) = F_0\bigl(1 + \alpha(z + \bar{z}) + R_2(z, \bar{z})\bigr)$ where $R_2$ is symmetric and holomorphic on $\{\lvert z\rvert < 1/4\}^2$ and vanishes to order $\ge 2$ at $(0, 0)$. Split $\Delta_2 = \Delta_{2, 0} + \Delta_{2, 1}$ with $\Delta_{2, 0} = z^2\partial_z^2 + \bar{z}^2\partial_{\bar{z}}^2 + \frac{z\bar{z}}{z - \bar{z}}(\partial_z - \partial_{\bar{z}})$ (degree $0$) and $\Delta_{2, 1} = -z^3\partial_z^2 - \bar{z}^3\partial_{\bar{z}}^2 - z^2\partial_z - \bar{z}^2\partial_{\bar{z}} + \frac{s}{4}(z + \bar{z}) - \frac{z\bar{z}}{z - \bar{z}}(z\partial_z - \bar{z}\partial_{\bar{z}})$ (degree $+1$). Direct differentiation gives $\Delta_{2, 0} F_0 = \frac{\Delta(\Delta - 3)}{2} F_0 = c_2 F_0$, $\Delta_{2, 1} F_0 = \frac{s - \Delta^2}{4}(z + \bar{z}) F_0$ (since $z\partial_z F_0 = \bar{z}\partial_{\bar{z}} F_0 = \frac{\Delta}{2} F_0$), $\Delta_{2, 0}\bigl((z + \bar{z}) F_0\bigr) = \frac{\Delta(\Delta - 1)}{2}(z + \bar{z}) F_0 = (c_2 + \Delta)(z + \bar{z}) F_0$, $\Delta_{2, 1}\bigl((z + \bar{z}) F_0\bigr) = F_0 \cdot O(\lambda^2)$ (since $\Delta_{2, 1}$ has degree $+1$ and $(z\partial_z - \bar{z}\partial_{\bar{z}})\bigl((z + \bar{z}) F_0\bigr) = (z - \bar{z}) F_0$ cancels the denominator in the cross term, giving $-z\bar{z} F_0$), and $(\Delta_2 - c_2)(F_0 R_2) = F_0 \cdot O(\lambda^2)$ (by the product rule, $\frac{z\bar{z}}{z - \bar{z}}(\partial_z - \partial_{\bar{z}})(F_0 R_2) = F_0\bigl[-\frac{\Delta}{2} R_2 + z\bar{z}\frac{(\partial_z - \partial_{\bar{z}}) R_2}{z - \bar{z}}\bigr]$ and similarly $\frac{z\bar{z}}{z - \bar{z}}(z\partial_z - \bar{z}\partial_{\bar{z}})(F_0 R_2) = F_0 z\bar{z}\frac{(z\partial_z - \bar{z}\partial_{\bar{z}}) R_2}{z - \bar{z}}$; since $R_2$ is symmetric and vanishes to order $\ge 2$, both $(\partial_z - \partial_{\bar{z}}) R_2$ and $(z\partial_z - \bar{z}\partial_{\bar{z}}) R_2$ are antisymmetric and hence divisible by $z - \bar{z}$ in the ring of holomorphic germs at $(0, 0)$, so after multiplying by $z\bar{z}$ both vanish to order $\ge 2$). Extracting the coefficient of $\lambda(\zeta_1 + \zeta_2) F_0$ in $(\Delta_2 - c_2) g_{\mathcal{O}}^{\delta, \delta} = 0$ yields $\Delta \alpha + \frac{s - \Delta^2}{4} = 0$, hence $\alpha = \frac{\Delta}{4} - \frac{s}{4\Delta}$ and $v_1 = 8(\frac{\Delta}{4} - \alpha) = \frac{2s}{\Delta}$.

Finally, for the cleared $\ell = 0, n = 2$ base case, (5.11) at $n = 2$ with $v_0 = 1$, $v_1 = 2s/\Delta$ gives
$$
2\Delta(2\Delta - 1)(\Delta + 1) v_2 = 2\Delta(\Delta - 1)^2 + 4s\Delta\bigl(2s + 2(\Delta - 1)\bigr) = 2\Delta(\Delta - 1 + 2s)^2
$$
(also checked in `verify.py` Stage 1e). Dividing by $2\Delta(\Delta + 1) > 0$ gives $w_2 = (2\Delta - 1) v_2 = (\Delta - 1 + 2s)^2 / (\Delta + 1)$. Linearity of (5.11) gives the recurrence for $w_n$ ($n \ge 3$) and $\tilde{w}_n$ ($n \ge 2$). For $s = 0$, $\frac{A(\Delta + 2m - 1)}{A(\Delta + 2m)} = \frac{(m - 1/2)(\Delta + m - 2)((\tau - 1)/2 + m - 1)((\Delta + \ell)/2 + m - 1)}{m(\Delta + m - 3/2)(\tau/2 + m - 1)((\Delta + \ell + 1)/2 + m - 1)}$; noting $(\Delta + \ell)/2 = \Delta - \tau/2$ and $(\Delta + \ell + 1)/2 = \Delta + (1 - \tau)/2$, this is precisely the $m$-th term ratio of ${}_4F_3(\frac{1}{2}, \frac{\tau-1}{2}, \Delta - \frac{\tau}{2}, \Delta - 1; \Delta - \frac{1}{2}, \Delta + \frac{1-\tau}{2}, \frac{\tau}{2}; r^2)$ in [RY16, Eq. (3.10)]. $\square$

### 5.3. Uniform polynomial bounds and radial tail enclosure

**Lemma 13 (Uniform Volterra coefficient bounds and geometric-ratio tail bound).**
*Let $v_n$, $w_n$, $\tilde{w}_n$ be defined as in Proposition 12 (including the smooth extensions to $\Delta = 1/2$ for $w_n$ and $\tau = 1$ for $\tilde{w}_n$).*
1. *($s = 0$.) If $\ell \ge 0$ is even and $\tau \ge 1$, then $0 \le v_{2m} \le 1$ for all $m \ge 0$. If $\ell = 0$ and $\Delta \in [1/2, 1]$, then $0 \le w_{2m} \le 1$ for all $m \ge 0$.*
2. *($0 \le s \le 5/4$, $p = 3$.) For all $n \ge 0$:*
   - *if $\ell = 0$ and $\Delta \ge 1$, then $0 \le v_n \le (n + 1)^3$;*
   - *if $\ell \ge 1$ and $\tau \ge 2$, then $0 \le v_n \le (n + 1)^3$;*
   - *if $\ell \ge 1$ and $\tau \ge 1$, then $0 \le \tilde{w}_n \le \max(1, \tau - 1)\,(n + 1)^3$.*
3. *($0 \le s \le 3/2$, $p = 4$.) If $\ell = 0$ and $\Delta \in [1/2, 1]$, then $\lvert w_n\rvert \le (n + 1)^4$ for all $n \ge 0$.*
4. *(Geometric-ratio tail bound.) Let $N \ge 1$, $p \ge 0$, $e \ge 0$ be integers, and set $q := \left(\frac{N + 3}{N + 2}\right)^p \left(\frac{N + 2}{N + 1}\right)^e r_*$. If $q < 1$, then for any real sequence $(c_n)_{n \ge 0}$ satisfying $\lvert c_n\rvert \le M (n + 1)^p$ for all $n > N$ (with $M \ge 0$),*
   $$
   \left\lvert \sum_{n = N + 1}^\infty (\pm 1)^n c_n n^e r_*^n \right\rvert
   \le M\, \frac{(N + 2)^p (N + 1)^e r_*^{N + 1}}{1 - q}.
   \tag{5.12}
   $$

*Proof.* Write $R_n := \frac{A(\Delta + n - 1)}{A(\Delta + n)} = \frac{n - 1}{n}\bigl(1 - \frac{1}{2\Delta + n - 3}\bigr)\bigl(1 - \frac{1}{\tau + n - 2}\bigr)\bigl(1 - \frac{1}{\Delta + \ell + n - 1}\bigr)$. Whenever $2\Delta + n - 3 \ge 1$, $\tau + n - 2 \ge 1$, and $\Delta + \ell + n - 1 \ge 1$, all three parenthesized factors lie in $[0, 1)$, so $0 \le R_n \le \frac{n - 1}{n} < 1$.

(1) For $\tau \ge 1$ and $n = 2m \ge 2$, we have $\Delta \ge 1$, so $2\Delta + n - 3 \ge 1$, $\tau + n - 2 \ge 1$, $\Delta + \ell + n - 1 \ge 2$; hence $0 \le R_{2m} < 1$, and $v_0 = 1$ gives $0 \le v_{2m} \le 1$ by induction. For $\ell = 0$ and $\Delta \in [1/2, 1]$, $w_0 = 2\Delta - 1 \in [0, 1]$, $w_2 = \frac{(\Delta - 1)^2}{\Delta + 1} \in [0, \frac{1/4}{3/2}] = [0, \frac{1}{6}] \subset [0, 1]$, and for $n = 2m \ge 4$, $2\Delta + n - 3 \ge 2$, $\Delta + n - 2 \ge 5/2$, $\Delta + n - 1 \ge 7/2$, so $0 \le R_{2m} < 1$ and $0 \le w_{2m} \le 1$ by induction.

(2) Let $(c_n)$ denote $v_n$ (with $M := 1$) in the first two subcases and $\tilde{w}_n$ (with $M := \max(1, \tau - 1) \ge 1$) in the third. We check $0 \le c_n \le M (n + 1)^3$ by strong induction on $n$. For $n = 0$: $c_0 = 1 \le M$ or $c_0 = \tau - 1 \in [0, M]$. For $n = 1$: since $2s \le 5/2 \le 8 \le 8M$, we have $0 \le 2s/\Delta \le 2s$ ($\ell = 0, \Delta \ge 1$), $0 \le \frac{2s(\Delta - 1)}{(\tau - 1)(\Delta + \ell)} \le 2s$ ($\ell \ge 1, \tau \ge 2$), and $0 \le \frac{2s(\Delta - 1)}{\Delta + \ell} \le 2s$ ($\ell \ge 1, \tau \ge 1$, as $0 < \Delta - 1 < \Delta + \ell$). Now let $n \ge 2$ and assume $0 \le c_k \le M(k + 1)^3$ for $0 \le k < n$. Since $\tau \ge 1$ and $\Delta \ge 1$, we have $0 \le R_n \le \frac{n - 1}{n}$, and for every $0 \le k \le n - 1$, $0 \le \Delta + k - 1 \le \Delta + n - 2$. Moreover, $\Delta + n - 2 \le 2\Delta + n - 3$ (as $\Delta \ge 1$), $\Delta + n - 2 < \Delta + \ell + n - 1$ (as $\ell \ge 0$), and $\tau + n - 2 \ge n - 1$. Therefore
$$
0 \le \frac{4s(\Delta + n - 2)(\Delta + k - 1)}{A(\Delta + n)}
\le \frac{4s}{n(n - 1)} \le \frac{5}{n(n - 1)}.
$$
By (5.11), $c_n \ge 0$ and, using $\sum_{k=0}^{n-2} (k + 1)^3 = \bigl(\frac{n(n - 1)}{2}\bigr)^2$,
$$
\frac{c_n}{M} \le \frac{n - 1}{n}(n - 1)^3 + \frac{5}{n(n - 1)}\left[n^3 + \frac{n^2(n - 1)^2}{2}\right].
$$
Writing $n = m + 2$ ($m \ge 0$), `verify.py` Stage 1f checks identically that
$$
n(n - 1)(n + 1)^3 - (n - 1)^5 - 5\left(n^3 + \frac{n^2(n - 1)^2}{2}\right)
= \frac{9}{2} m^4 + 26 m^3 + \frac{107}{2} m^2 + 40 m + 3 > 0.
$$
Dividing by $n(n - 1) > 0$ gives $c_n \le M(n + 1)^3$.

(3) For $\ell = 0$, $\Delta \in [1/2, 1]$, and $0 \le s \le 3/2$ ($4s \le 6$): $\lvert w_0\rvert = 2\Delta - 1 \le 1 = 1^4$; $\lvert w_1\rvert = 2s(2 - 1/\Delta) \le 3 \cdot 1 = 3 \le 2^4$; and since $\Delta - 1 \in [-1/2, 0]$ and $2s \in [0, 3]$, $\Delta - 1 + 2s \in [-1/2, 3]$, so $\lvert w_2\rvert = \frac{(\Delta - 1 + 2s)^2}{\Delta + 1} \le \frac{9}{3/2} = 6 \le 3^4$. Now let $n \ge 3$ and assume $\lvert w_k\rvert \le (k + 1)^4$ for $0 \le k < n$. Then $2\Delta + n - 3 \ge n - 2 \ge 1$, $\Delta + n - 2 \ge 3/2 \ge 1$, and $\Delta + n - 1 \ge 5/2 \ge 1$, so $0 \le R_n \le \frac{n - 1}{n}$. For $0 \le k \le n - 1$, note that at $k = 0$ we have $\lvert \Delta - 1\rvert = 1 - \Delta \le 1/2 < 3/2 \le \Delta + n - 2$, while for $k \ge 1$ we have $0 \le \Delta + k - 1 \le \Delta + n - 2$; thus $\lvert \Delta + k - 1\rvert \le \Delta + n - 2 < \Delta + n - 1$ for all $0 \le k \le n - 1$. Canceling $(\Delta + n - 2)$ against the factor $(\tau + n - 2)$ of $A(\Delta + n)$ gives
$$
\frac{4s(\Delta + n - 2)\lvert \Delta + k - 1\rvert}{A(\Delta + n)}
= \frac{4s \lvert \Delta + k - 1\rvert}{n(2\Delta + n - 3)(\Delta + n - 1)}
\le \frac{6}{n(n - 2)}.
$$
Applying the triangle inequality to (5.11) and using Faulhaber's formula $S_4(n - 1) := \sum_{j=1}^{n-1} j^4 = \frac{(n-1)n(2n-1)(3(n-1)^2 + 3(n-1) - 1)}{30}$ (verified by $S_4(0) = 0$ and the telescoping identity $S_4(K+1) - S_4(K) = (K+1)^4$ in Stage 1f), we write $n = m + 3$ ($m \ge 0$); Stage 1f checks identically that
$$
n(n - 2)(n + 1)^4 - (n - 2)(n - 1)^5 - 6\bigl(n^4 + 2 S_4(n - 1)\bigr)
= \frac{33}{5} m^5 + 77 m^4 + 348 m^3 + 724 m^2 + \frac{3002}{5} m + 46 > 0.
$$
Dividing by $n(n - 2) > 0$ yields $\lvert w_n\rvert \le (n + 1)^4$.

(4) Set $a_n := (n + 1)^p n^e r_*^n > 0$ for $n \ge N + 1$. Since $x \mapsto 1 + 1/x$ is strictly decreasing on $(0, \infty)$, for every $n \ge N + 1$ we have $\frac{a_{n+1}}{a_n} = \bigl(1 + \frac{1}{n+1}\bigr)^p \bigl(1 + \frac{1}{n}\bigr)^e r_* \le q < 1$. Hence $a_{N+1+j} \le a_{N+1} q^j$ for all $j \ge 0$, and summing the geometric series gives $\sum_{n=N+1}^\infty a_n \le a_{N+1}/(1 - q)$. Multiplying by $M$ and applying the triangle inequality gives (5.12). $\square$

### 5.4. Diagonal $t$-series and conjugated transverse Casimir recursion

Along the diagonal $b = 0$ ($z = \bar{z} = (1 + t)/2$), $r(t) = r_* \exp(\ell_t(t))$. For $\lvert t\rvert$ sufficiently small that $r_* \exp(\lvert \ell_t(t)\rvert) < 1$, the double series $\sum_{n=0}^\infty \sum_{e=0}^\infty (\pm 1)^n c_n r_*^n \frac{(n \ell_t(t))^e}{e!}$ (with $0^0 := 1$) converges absolutely (since $\sum_n \lvert c_n\rvert (r_* e^{\lvert \ell_t(t)\rvert})^n < \infty$ by Lemma 13), so for $\hat{g}(t, b) := (4r_*)^{-\Delta} g(t, b)$ (or its pole-cleared multiple by $2\Delta - 1$ or $\tau - 1$),
$$
\hat{g}_0(t) := \hat{g}(t, 0) = \exp\bigl(\Delta \ell_t(t)\bigr) \cdot \frac{1}{1 - r(t)^2} \sum_{e=0}^\Lambda \frac{\ell_t(t)^e}{e!}\, S_e^{\pm} + O(t^{\Lambda + 1}),
\qquad
S_e^{\pm} := \sum_{n=0}^\infty (\pm 1)^n c_n n^e r_*^n,
\tag{5.13}
$$
with $+$ for $\tilde{g}_{\mathcal{O}}$ (and $g_{\mathcal{O}}^{0,0}$) and $-$ for $g_{\mathcal{O}}^{\delta, \delta}$. Truncating $S_e^{\pm}$ at $n = N_{\mathrm{rad}}$ leaves a remainder rigorously bounded by (5.12).

**Lemma 14 (Conjugated quadratic Casimir and transverse $(t, b)$ recursion).**
*In the coordinates (3.12), let $g(t, b) = \sum_{k=0}^\infty g_k(t) b^k$ be symmetric and holomorphic near $(t, w) = (0, 0)$ (so each $g_k$ is holomorphic near $t = 0$). Define the polynomials*
$$
\begin{aligned}
P_0(t) &= \frac{1}{4}(1 + t - t^2 - t^3), & P_2(t) &= -\frac{1}{4} - \frac{3}{4} t, & Q_1(t) &= \frac{1}{2} - t - \frac{3}{2} t^2, \\
R_0(t) &= -\frac{3}{4}(1 + 2t + t^2), & S_2(t) &= -\frac{5}{4} - \frac{3}{4} t.
\end{aligned}
\tag{5.14}
$$
*Let $\Delta_2^{(\Delta_{12}, \Delta_{34})}$ denote the $d = 3$ quadratic Casimir operator of [DO04, Eqs. (2.2)–(2.4)] and [HOR13, Eqs. (2.5), (2.7)] (with $a = -\Delta_{12}/2$, $b_{\mathrm{HOR}} = \Delta_{34}/2$, $\varepsilon_{\mathrm{HOR}} = 1/2$). Then, with $s = \delta^2$:*
1. *$\Delta_2^{(\delta, \delta)} = \Delta_2^{(0, 0)} + \frac{s}{4}(1 + t)$, and $v^{\delta/2} \Delta_2^{(-\delta, \delta)} v^{-\delta/2} = \Delta_2^{(0, 0)} - \frac{s}{2}\frac{1 - t^2 + b}{(1 - t)^2 - b}$.*
2. *If $g$ satisfies $(\Delta_2^{(0, 0)} + V_{\mathrm{mode}} - c_2) g = 0$ with $V_0 = 0$ (mode $0$: $g_{\mathcal{O}}^{0,0}$), $V_1 = -\frac{s}{2}\frac{1 - t^2 + b}{(1 - t)^2 - b}$ (mode $1$: $\tilde{g}_{\mathcal{O}}$), or $V_2 = \frac{s}{4}(1 + t)$ (mode $2$: $g_{\mathcal{O}}^{\delta, \delta}$), then for every $k \ge 0$ (with $g_{-1} \equiv 0$),*
   $$
   \begin{aligned}
   -4(k + 1)^2 P_0 g_{k+1}
   &= P_0 g_k'' + (R_0 + 2k Q_1) g_k' + \bigl(2k(2k - 1) P_2 + 2k S_2 - c_2\bigr) g_k \\
   &\quad + P_2 g_{k-1}'' - \left(k - 1 + \frac{1}{4}\right) g_{k-1}' + \mathcal{W}_k,
   \end{aligned}
   \tag{5.15}
   $$
   *where $\mathcal{W}_k = 0$ (mode $0$), $\mathcal{W}_k = \frac{s}{4}(1 + t) g_k$ (mode $2$), and in mode $1$, $\mathcal{W}_k = -\frac{s}{2}\bigl((1 - t^2) U_k + U_{k-1}\bigr)$ with $U_{-1} \equiv 0$ and $(1 - t)^2 U_k = g_k + U_{k-1}$. Since $P_0(0) = 1/4 \neq 0$ and $(1 - 0)^2 = 1 \neq 0$, the Taylor jet of $g_0(t)$ modulo $t^{\Lambda + 1}$ uniquely determines $g_k(t)$ modulo $t^{\Lambda - 2k + 1}$ for every $k = 1, \dots, K$.*

*Proof.*
(1) For $(\delta, \delta)$, $a = -\delta/2, b_{\mathrm{HOR}} = \delta/2$, so $a + b_{\mathrm{HOR}} = 0$ and $-a b_{\mathrm{HOR}}(z + \bar{z}) = \frac{s}{4}(1 + t)$. For $(-\delta, \delta)$, $a = b_{\mathrm{HOR}} = \delta/2$, so $a + b_{\mathrm{HOR}} + 1 = \delta + 1$ and $a b_{\mathrm{HOR}} = s/4$. On $h(z)$, letting $f(z) = (1 - z)^{-\delta/2} h(z)$, we have $f' = (1 - z)^{-\delta/2}(h' + \frac{\delta}{2(1-z)} h)$ and $f'' = (1 - z)^{-\delta/2}(h'' + \frac{\delta}{1-z} h' + \frac{\delta(\delta + 2)}{4(1-z)^2} h)$, so
$$
(1 - z)^{\delta/2}\bigl[z^2(1 - z)\partial_z^2 - (\delta + 1) z^2 \partial_z - \tfrac{s}{4} z\bigr](1 - z)^{-\delta/2} h
= z^2(1 - z) h'' - z^2 h' - \frac{s}{4}\frac{z}{1 - z} h,
$$
since the $h'$ shift $z^2 \delta - \delta z^2 = 0$ and the $h$ coefficient is $\frac{1}{1-z}\bigl[\frac{\delta(\delta+2)}{4} z^2 - \frac{\delta(\delta+1)}{2} z^2 - \frac{\delta^2}{4} z(1 - z)\bigr] = -\frac{\delta^2}{4}\frac{z}{1-z}$. For the cross term, $(1 - z)^{\delta/2}(1 - z)\partial_z[(1 - z)^{-\delta/2} h] = (1 - z) h_z + \frac{\delta}{2} h$, and subtracting the $\bar{z}$ counterpart cancels $\frac{\delta}{2} h - \frac{\delta}{2} h = 0$. Summing the $z$ and $\bar{z}$ potentials gives $-\frac{s}{4}\bigl(\frac{z}{1-z} + \frac{\bar{z}}{1-\bar{z}}\bigr) = -\frac{s}{4}\frac{z + \bar{z} - 2z\bar{z}}{(1-z)(1-\bar{z})} = -\frac{s}{2}\frac{1 - t^2 + b}{(1-t)^2 - b}$ (since $4(1-z)(1-\bar{z}) = (1-t)^2 - b$ and $2(z + \bar{z} - 2z\bar{z}) = 2(1 + t) - ((1+t)^2 - b) = 1 - t^2 + b$). All identities are verified in `verify.py` Stage 1b. Since $\tilde{g}_{\mathcal{O}} = v^{\delta/2} g_{\mathcal{O}}^{-\delta, \delta}$ (with $v^{-\delta/2} = (1 - z)^{-\delta/2}(1 - \bar{z})^{-\delta/2}$ holomorphic near $(1/2, 1/2)$) and $\Delta_2^{(-\delta, \delta)} g_{\mathcal{O}}^{-\delta, \delta} = c_2 g_{\mathcal{O}}^{-\delta, \delta}$ (by (C4)(3), extended from $\bar{z} = z^*$ with $z \notin \mathbb{R}$ by the identity principle), $\tilde{g}_{\mathcal{O}}$ obeys mode $1$; by linearity, any $(\Delta, s)$-dependent scalar multiple (such as $(4r_*)^{-\Delta}(2\Delta - 1)$ or $(4r_*)^{-\Delta}(\tau - 1)$) obeys the same PDE.

(2) Substituting $\partial_z = \partial_t + \partial_w$ and $\partial_{\bar{z}} = \partial_t - \partial_w$ into $\Delta_2^{(0, 0)}$ gives
$$
\Delta_2^{(0, 0)} = (P_0 + P_2 b)(\partial_t^2 + \partial_w^2) + w(Q_1 + Q_3 b)\partial_t \partial_w + (R_0 + R_2 b)\partial_t + (P_0 + S_2 b)\frac{1}{w}\partial_w,
$$
with $Q_3 = -1/2$ and $R_2 = -1/4$ (verified identically in `verify.py` Stage 1a). Acting on $g = \sum_{j \ge 0} g_j(t) w^{2j}$ and using $\partial_w^2(w^{2j}) = 2j(2j-1) w^{2j-2}$, $\frac{1}{w}\partial_w(w^{2j}) = 2j w^{2j-2}$, $2(k+1)(2k+1) + 2(k+1) = 4(k+1)^2$, and $2(k-1) Q_3 + R_2 = -(k - 1) - 1/4$, extracting $[w^{2k}]$ yields (5.15). In mode $1$, setting $U(t, b) := g(t, b) / ((1 - t)^2 - b) = \sum_{k \ge 0} U_k(t) b^k$ (holomorphic near $(0, 0)$) gives $((1-t)^2 - b) U = g$, i.e. $(1 - t)^2 U_k = g_k + U_{k-1}$, and $[b^k]\bigl((1 - t^2 + b) U\bigr) = (1 - t^2) U_k + U_{k-1}$. Notice that computing $g_{k+1} \bmod t^{\Lambda - 2(k+1) + 1}$ uses only $g_k$ (and $g_{k-1}$) up to their second $t$-derivatives modulo $t^{\Lambda - 2k - 1}$, which depend only on $g_k \bmod t^{\Lambda - 2k + 1}$ (and $g_{k-1} \bmod t^{\Lambda - 2k + 1}$). $\square$

*Remark 5.1 (Uniqueness of blocks in $\mathcal{I}_\Lambda$).* Combining Proposition 12, (5.13), and Lemma 14 shows that for every unitary primary $\mathcal{O}$ in the stated range, the $(t, b)$-jets of $g_{\mathcal{O}}^{0,0}$, $\tilde{g}_{\mathcal{O}}$, and $g_{\mathcal{O}}^{\delta, \delta}$ up to weighted degree $\Lambda$ depend solely on $(\Delta_{\mathcal{O}}, \ell_{\mathcal{O}}, \delta^2)$ (we therefore denote them $g_{\Delta, \ell}^{0,0}$, $\tilde{g}_{\Delta, \ell}^{(\delta)}$, $g_{\Delta, \ell}^{\delta, \delta}$). In particular, no pole-recursion convergence theorem is required.

---

## 6. Rigorous Ball-Arithmetic Certification and Proofs of the Main Results

### 6.1. Ball arithmetic and 1D/2D Taylor models

The standalone verifier `verify.py` executes in arbitrary-precision midpoint-radius ball arithmetic using `python-flint` (`arb`, `arb_poly`, `arb_mat`), which guarantees inclusion isotonicity via outward rounding at any working precision: if $x_i \in X_i$ and $\mathrm{op}$ is a supported arithmetic, polynomial, matrix, or transcendental operation (`+`, `-`, `*`, `/`, `sqrt`, `exp`, `log`, `abs`), then $\mathrm{op}(x_1, \dots) \in \mathrm{op}(X_1, \dots)$. Exact rationals $q = p/q_0 \in \mathbb{Q}$ are converted via `arb(fmpq(p, q_0))`, enclosing $q$. The constant balls `UNIT` $= \mathrm{arb}(0, 1)$ and `ZERO_ONE` $= \mathrm{arb}(1, 1)/2$ are explicitly verified at startup to contain $\{-1, 0, 1\}$ and $\{0, 1\}$, respectively; by convexity of balls, $[-1, 1] \subseteq \mathrm{UNIT}$ and $[0, 1] \subseteq \mathrm{ZERO\_ONE}$ (even if the radius exponent rounds slightly outward). The predicate `is_pos(X)` (resp. `is_nonneg(X)`) returns `True` only when `X.is_finite()` and every real number in $X$ satisfies $x > 0$ (resp. $x \ge 0$). For any finite ball $X$, `X.abs_upper()` returns an exact nonnegative `arb` upper bound on $\sup_{x \in X} \lvert x\rvert$, and `X.lower()` returns an exact `arb` lower bound on $\inf_{x \in X} x$. Guards testing whether a remainder, coefficient, weight, or parameter ball may be skipped use `r.is_zero() is False` or a direct `.is_zero()` check (both exact because `arb.is_zero()` returns `True` if and only if the ball is the exact singleton $\{0\}$, avoiding the three-valued ball inequality `r != 0`).

- **1D Taylor models (`TM1`).** A `TM1` is a pair $(P, R)$ consisting of an `arb_poly` $P(v) = \sum_{i=0}^d P_i v^i$ (with ball coefficients $P_i$) and a ball $R$. We say $(P, R)$ *encloses* a function $f : [-1, 1] \to \mathbb{R}$ if for every $v \in [-1, 1]$ there exist real numbers $c_i \in P_i$ ($0 \le i \le d$) and $\rho \in R$ (which may depend on $v$) such that $f(v) = \sum_{i=0}^d c_i v^i + \rho$.
- **2D Taylor models (`TM2`).** A `TM2` of $u$-degree $d_s$ is a list $[(P^{(0)}, R^{(0)}), \dots, (P^{(d_s)}, R^{(d_s)})]$ of $d_s + 1$ `TM1`s. It *encloses* $F : [-1, 1]^2 \to \mathbb{R}$ if for every $(v, u) \in [-1, 1]^2$ there exist real numbers $c_{j, i} \in P_i^{(j)}$ and $\rho_j \in R^{(j)}$ such that $F(v, u) = \sum_{j=0}^{d_s} \bigl(\sum_i c_{j, i} v^i + \rho_j\bigr) u^j$.

On a closed $\Delta$-interval $[d_{\mathrm{lo}}, d_{\mathrm{hi}}]$ with exact midpoint $D_0 = (d_{\mathrm{lo}} + d_{\mathrm{hi}})/2$ and half-width $h = (d_{\mathrm{hi}} - d_{\mathrm{lo}})/2$, we parameterize $\Delta = D_0 + h v$ ($v \in [-1, 1]$). Likewise, on an $s = \delta^2$ strip $[s_a, s_b]$ with midpoint $s_0 = (s_a + s_b)/2$ and half-width $w = (s_b - s_a)/2$, we parameterize $s = s_0 + w u$ ($u \in [-1, 1]$). For a tile $[s_1, s_2] \times [e_1, e_2]$ with $s_2 < e_1$, we set $\Delta_\sigma = s_c + h_s x_s$, $\Delta_\varepsilon = e_c + h_e x_e$ ($x_s, x_e \in [-1, 1]$), $\bar{\Delta} = b_c + h_b x_b$ with $b_c = (s_c + e_c)/2$, $h_b = (h_s + h_e)/2$, and $x_b = w_s x_s + w_e x_e \in [-1, 1]$ where $w_s = h_s / (h_s + h_e)$ and $w_e = h_e / (h_s + h_e)$ (both $0$ if $h_s = h_e = 0$). Since $\Delta_\varepsilon - \Delta_\sigma \in [e_1 - s_2, e_2 - s_1] \subset (0, \infty)$, we have $s = (\Delta_\varepsilon - \Delta_\sigma)^2 \in [s_{\mathrm{lo}}, s_{\mathrm{hi}}] := [(e_1 - s_2)^2, (e_2 - s_1)^2]$; setting $s_{t,0} = (s_{\mathrm{lo}} + s_{\mathrm{hi}})/2$ and $w_t = (s_{\mathrm{hi}} - s_{\mathrm{lo}})/2$, the rescaled variable $\tilde{u} := ((\Delta_\varepsilon - \Delta_\sigma)^2 - s_{t,0})/w_t$ (or $0$ if $w_t = 0$) lies in $[-1, 1]$. Whenever $[s_{\mathrm{lo}}, s_{\mathrm{hi}}] \subseteq [s_a, s_b]$, setting $u_c := (s_{t,0} - s_0)/w$ and $r_u := w_t / w$ (both $0$ if $w = 0$) satisfies $s_0 + w(u_c + r_u \tilde{u}) = s_{t,0} + w_t \tilde{u} = s$ and $u = u_c + r_u \tilde{u} \in [-1, 1]$ for all $\tilde{u} \in [-1, 1]$. On $W \times [101/100, 3/2]$, every mixed tile obeys $s_{\mathrm{lo}} \ge (101/100 - 1081/2000)^2 = 881721/4000000 > 11/50$ and $s_{\mathrm{hi}} \le (3/2 - 1/2)^2 = 1$, so all $\Lambda \le 11$ mixed tiles share the single strip $[s_a, s_b] = [11/50, 1] \subset [0, 5/4]$. For $\Lambda \ge 13$, `pick_s_strip` selects the narrower shared strip $[79/100, 81/100]$ (when $\Lambda \ge 17$ and $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$ fits inside it), $[77/100, 83/100]$, or $[19/25, 17/20]$ before falling back to $[11/50, 1]$ or the exact tile interval $[s_{\mathrm{lo}}, s_{\mathrm{hi}}]$; `verify_tile_pre` enforces $s_a \le s_{\mathrm{lo}}$ and $s_{\mathrm{hi}} \le s_b$ via `require`. In `certificates.json`, all 84 mixed tiles at $\Lambda = 11$ share $[11/50, 1]$, and all 40 mixed tiles at $\Lambda = 15$ satisfy $[s_{\mathrm{lo}}, s_{\mathrm{hi}}] \subseteq [776161/1000000, 13097161/16000000] \subset [77/100, 83/100]$ (since $776161/1000000 = 0.776161 > 0.77$ and $13097161/16000000 = 0.8185725625 < 0.83$), so they share the single strip $[77/100, 83/100]$.

### 6.2. Soundness of Taylor-model operations and branch-and-bound certifiers

**Lemma 15 (Soundness of `TM1`/`TM2` arithmetic, batched contraction, and positivity certifiers).**
1. *(Taylor-model primitives.) All `TM1` and `TM2` operations in `verify.py` (`poly_norm1`, `poly_trunc`, `tm1_add`, `tm1_sub`, `tm1_scale`, `tm1_bound`, `tm1_mul`, `tm1_mul_exact_poly`, `tm1_mul_bounded`, `tm1_mul_lin`, `tm1_inv_lin`, `tm1_one_minus_c_inv_lin`, `tm2_add`, `tm2_scale`, `tm2_mul_s`, `tm2_shrink`, `tm2_bound`, `tm2_mul_tm1_bounded`, `tm2_mul_lin_v`) preserve enclosure semantics on $[-1, 1]$ and $[-1, 1]^2$. Consequently, `build_block_d0_tm1` and `build_block_mixed_tm2` return rigorous `TM1`/`TM2` enclosures of every $(t, b)$-coefficient $(m, k) \in \mathcal{I}_\Lambda$ of $(4r_*)^{-\Delta} g_{\Delta, \ell}^{0,0}$ and of $\bigl((4r_*)^{-\Delta}\tilde{g}_{\Delta, \ell}^{(\delta)},\, (4r_*)^{-\Delta}(-1)^\ell g_{\Delta, \ell}^{\delta, \delta}\bigr)$ (multiplied by $2\Delta - 1$ or $\tau - 1$ when `clear_pole` is `True`) across their validated domains.*
2. *(Contraction, Ruffini–Horner shift, and trimming.) `contract_tm1`, `contract_tm2_pair`, `contract_tm2_batch`, and `build_tail_poly_oux` return polynomial-grid-plus-remainder enclosures valid for all $(v, x) \in [-1, 1]^2$, $(v, \tilde{u}, x_b) \in [-1, 1]^3$, and $(\omega, u, x) \in [0, 1]^2 \times [-1, 1]$, respectively.*
3. *(Branch-and-bound positivity and $2 \times 2$ positive definiteness.) Whenever `certify_scalar_vx`, `certify_scalar_diag_xx`, `certify_om_vse`, `certify_tail_scalar`, or `_certify_sig_2d` returns without raising `RuntimeError`, the enclosed real function is strictly positive at every point of its input domain. Whenever `certify_psd2_vse`, `certify_tail_psd2`, or `_certify_iso_2d` returns without raising `RuntimeError`, the enclosed real symmetric $2 \times 2$ matrix is strictly positive definite at every point of its input domain.*

*Proof.*
(1) For `poly_norm1(P)`, if $c_i \in P_i$ and $v \in [-1, 1] \subseteq \mathrm{UNIT}$, then $\sum_i c_i v^i \in P(\mathrm{UNIT})$, so $\lvert \sum_i c_i v^i\rvert \le P(\mathrm{UNIT}).\mathrm{abs\_upper}()$. For `poly_trunc(P, d)`, writing $\sum_i c_i v^i = \sum_{i \le d} c_i v^i + v^{d+1} \sum_{i > d} c_i v^{i-d-1}$, we have $v^{d+1} \in [-1, 1] \subseteq \mathrm{UNIT}$ and the shifted polynomial value lies in $P.\mathrm{right\_shift}(d+1)(\mathrm{UNIT})$, so the truncated tail lies in $P.\mathrm{right\_shift}(d+1)(\mathrm{UNIT}) \cdot \mathrm{UNIT}$. Linearity (`add`, `sub`, `scale`) and `tm1_bound` follow from inclusion isotonicity and the triangle inequality. For `tm1_mul`, $(P_a^* + \rho_a)(P_b^* + \rho_b) = P_a^* P_b^* + P_a^* \rho_b + P_b^* \rho_a + \rho_a \rho_b$, and for any $M \ge 0$ and $\rho \in R$, $[-M\lvert \rho\rvert, M\lvert \rho\rvert] \subseteq (M \lvert R\rvert)\cdot \mathrm{UNIT}$. For `tm1_mul_bounded(A, B, b_sup, d)` (given $\lvert f_b(v)\rvert \le b_{\mathrm{sup}}$ for all $v \in [-1, 1]$ with $b_{\mathrm{sup}}$ an exact nonnegative `arb`), $f_a(v) f_b(v) = P_a^*(v) P_b^*(v) + P_a^*(v)\rho_b + f_b(v)\rho_a$, and $\lvert f_b(v)\rho_a\rvert \le b_{\mathrm{sup}}\lvert \rho_a\rvert$, so $f_b(v)\rho_a \in (b_{\mathrm{sup}}\lvert R_a\rvert)\cdot \mathrm{UNIT}$. For `tm1_inv_lin(a, b, d)`, `require(is_pos(a - abs(b)))` guarantees that for all $a_* \in a$, $b_* \in b$, and $v \in [-1, 1]$, $a_* + b_* v \ge a_* - \lvert b_*\rvert > 0$; the exact geometric-series identity
$$
\frac{1}{a_* + b_* v} = \sum_{j=0}^d \frac{(-b_*)^j}{a_*^{j+1}} v^j + \frac{(-b_*)^{d+1} v^{d+1}}{a_*^{d+1}(a_* + b_* v)}
$$
shows that the remainder has modulus at most $\lvert b_* \cdot (-b_*)^d / a_*^{d+1}\rvert / (a_* - \lvert b_*\rvert)$, enclosed by $(\lvert b \cdot \mathrm{cur}\rvert / (a - \lvert b\rvert))\cdot \mathrm{UNIT}$. In `tm2_mul_s`, multiplying $\sum_{j=0}^{d_s} f_j(v) u^j$ by $s_0 + w u$ either raises the $u$-degree to $d_s + 1 \le d_{s,\mathrm{cap}}$ with no truncation, or folds $w f_{d_s}(v) u^{d_s + 1}$ (bounded in modulus by $\lvert w\rvert \cdot \mathrm{tm1\_bound}(f_{d_s})$ since $\lvert u\rvert \le 1$) into $R^{(0)}$. In `tm2_shrink` (used by `taper_degs` at higher radial levels $n$ in `build_block_mixed_tm2`), every dropped $u^j$ ($j > d_{s,\mathrm{new}}$) is bounded by $\mathrm{tm1\_bound}(f_j)$ and folded into $R^{(0)}$, and every kept $f_j$ is truncated in $v$ via `poly_trunc`.

In `_ratio_R_tm1`, each factor $1 - 1/y$ is checked to satisfy $y \in [y_{\mathrm{lo}}, y_{\mathrm{hi}}]$ with $y_{\mathrm{lo}} \ge 1$ in exact `Fraction` arithmetic, so $0 \le 1 - 1/y \le 1 - 1/y_{\mathrm{hi}}$ (strictly monotone), validating `f_sup` and `sup_b`. In `_factor_Q_tm1`, all three linear denominator factors are checked strictly positive in exact `Fraction` arithmetic (and for $\ell \ge 1$, $y_3 = \Delta + \ell + n - 1 \ge \ell + 1$, so $0 \le 1 - (\ell + 1)/y_3 \le 1 - (\ell + 1)/y_{3,\mathrm{hi}}$), validating `Qsup`. In `build_block_d0_tm1` and `build_block_mixed_tm2`, the preconditions of Proposition 12 and Lemma 13 are enforced by `require` (specifically, $p = 0, M = 1$ for $s = 0$; $p = 4, M = 1$ for cleared $\ell = 0$, $s_{\mathrm{hi}} \le 3/2$; $p = 3, M = \max(1, d_{\mathrm{hi}} - \ell - 1)$ for cleared $\ell \ge 1$, $s_{\mathrm{hi}} \le 5/4$; $p = 3, M = 1$ for uncleared $\ell = 0, d_{\mathrm{lo}} \ge 1$ or $\ell \ge 1, d_{\mathrm{lo}} \ge \ell + 2$, $s_{\mathrm{hi}} \le 5/4$). The running sum `Tacc` accumulates $\sum_{k=0}^{n-2} (\Delta + k - 1) c_k$ for (5.11), `tail_err` enforces $1 - q > 0$ and encloses (5.12), `finish_g0` evaluates (5.13) with exact-degree multiplication by `exp_D_ell_t` (using `tm1_mul_exact_poly`), and `_evolve_casimir_tm1` / `_evolve_casimir_tm2` implement (5.15) of Lemma 14 (with `gs` negated for odd $\ell$ to form $(-1)^\ell g^{\delta, \delta}$). Note that in `Basis`, `p1_inv` computes exact truncated power-series reciprocals (for $1 - r(t)^2$, $P_0(t)$, and $(1 - t)^2$, all with nonzero constant term) in ball arithmetic, and `ell_t`, `base_tb`, `log4v_pow`, `pi_c`, and `dual_tb_poly` directly implement (4.1)–(4.3).

(2) In `contract_tm1`, `contract_tm2_pair`, `contract_tm2_batch`, and `build_tail_poly_oux`, any trailing $x^p$ term ($p \ge p_{\mathrm{end}}$) is dropped only after adding a rigorous upper bound $b_p$ on its supremum over all $(v, u, x) \in [-1, 1]^3$ (or $(\omega, u, x) \in [0, 1]^2 \times [-1, 1] \subset [-1, 1]^3$)—computed using `tm1_bound`/`tm2_bound`, which include both polynomial and remainder parts—into the accumulated nonnegative remainder scalar; the choice of threshold `tol` affects only tightness, never soundness. For kept indices $0 \le p < p_{\mathrm{end}}$, every `TM2` remainder $\rho_{i, j} u^j$ satisfies $\lvert \sum_{j=0}^{d_s} \rho_{i, j} u^j\rvert \le \sum_j \lvert R_{i, j}\rvert \le r_i$ on $u \in [-1, 1]$, so multiplying by $\lvert W^{(p)}_i\rvert$ and summing (using $\lvert x_b\rvert^p \le 1$) encloses all remainder contributions in `rem.abs_upper() * UNIT` (or `rem * UNIT` in `contract_tm2_pair`, where `rem` encloses the nonnegative sum of `abs_upper()` bounds). In `contract_tm2_batch`, `_pack_om_mat` places the polynomial coefficient $P_{t; i, j, k}$ in entry $(i, j n_v + k)$ and $P_{s; i, j, k}$ in entry $(n_{\mathrm{all}} + i, j n_v + k)$ of $G \in \mathrm{arb\_mat}(2 n_{\mathrm{all}}, n_u n_v)$ (zero-padded to the maximum length $n_v$), and stacking $[W_{45}^{-, (p)}, W_3^{(p)}]$ as rows of $W_{\mathrm{mat}}$ computes $\sum_{i=0}^{n_{\mathrm{all}}-1} (W_{45, i}^{-, (p)} P_{t; i, j, k} + W_{3, i}^{(p)} P_{s; i, j, k})$ by a single rigorous `arb_mat` product $W_{\mathrm{mat}} G$. Next, `_shift_u_tm2_poly` performs $d$ passes of Ruffini–Horner synthetic division by $(u - u_c)$ (after pass $i$, the first $i + 1$ entries are the Taylor coefficients of $\sum_j P_j(v) (u_c + y)^j$ at $y^0, \dots, y^i$ and the remaining entries are the quotient by $(u - u_c)^{i+1}$) and scales the $j$-th entry by $r_u^j$, yielding $\sum_j Q_j(v) \tilde{u}^j = \sum_j P_j(v)(u_c + r_u \tilde{u})^j$. Dropping trailing $\tilde{u}^j$ terms adds `poly_norm1(Q_j)` (valid since $\lvert \tilde{u}\rvert \le 1$ and $\lvert x_b\rvert \le 1$) into `rem`.

(3) Each certifier maintains a stack of closed rational subboxes whose union initially equals the entire domain; a subbox is discarded only when its acceptance test passes, and otherwise is either replaced by two closed halves whose union equals it or (in `certify_tail_scalar` and `certify_tail_psd2`) replaced by the exact same global subbox with an affinely re-centered polynomial representation (with `max_boxes`, center, and periodic corner checks failing closed via `RuntimeError`; every stack pop increments `boxes`, guaranteeing termination). Thus, if the loop terminates normally, every point $z_*$ of the domain lies in some accepted subbox $B$ with exact rational center $z_c$ and half-widths $r$.

We justify the acceptance test by the *fixed-representative* principle. Fix an arbitrary $z_* \in B$. By the enclosure semantics, there exist *fixed* real coefficients $c^*$ inside the polynomial-coefficient balls and *fixed* real constants $\rho^*$ inside the remainder balls (and fixed exact constants such as $\log(4r_*)$, $w_s$, $w_e$, $1/w_t$ inside their enclosing balls) such that the resulting *smooth* function $\widetilde{F}$ (with $\rho^*$ held constant across all of $B$, so all its partial derivatives vanish) satisfies $\widetilde{F}(z_*) = F(z_*)$.
- *Scalar 1D-Taylor + MVT (`certify_scalar_vx`, `certify_scalar_diag_xx`, `certify_om_vse`):* Write $z = (v, y)$ where $y = x$ (or $y = (x_s, x_e)$). By Taylor's theorem of order $2$ in $v$ at $y = y_c$ and the mean-value theorem along the segment from $(v_*, y_c)$ to $(v_*, y_*)$, there exist $\xi \in [v_c - r_v, v_c + r_v] \subseteq V$ and $\tilde{y}$ in the $y$-box $Y$ such that
  $$
  \widetilde{F}(v_*, y_*) = \widetilde{F}(v_c, y_c) + \partial_v \widetilde{F}(v_c, y_c)(v_* - v_c) + \frac{1}{2}\partial_v^2 \widetilde{F}(\xi, y_c)(v_* - v_c)^2 + \nabla_y \widetilde{F}(v_*, \tilde{y}) \cdot (y_* - y_c).
  $$
  The helper `_quad1_lb(f1, f2, rv)` produces a ball `dlb` containing a real lower bound on $a d_v + \frac{1}{2} b d_v^2$ for every $a \in f_1$, $b \in f_2$, and $\lvert d_v\rvert \le r_v$ (with $f_1, f_2, \mathrm{rv}$ enclosing $\partial_v \widetilde{F}(v_c, y_c)$, $\partial_v^2 \widetilde{F}(V, y_c)$, and $r_v$). When all three balls are finite, set $g := f_1.\mathrm{abs\_upper}() \ge \lvert a\rvert$, $r_u := \mathrm{rv}.\mathrm{abs\_upper}() \ge r_v$, $m := f_2.\mathrm{lower}() \le b$, and $\sigma_v := \lvert d_v\rvert \in [0, r_u]$, so $a d_v + \frac{1}{2} b d_v^2 \ge \varphi(\sigma_v) := -g \sigma_v + \frac{1}{2} m \sigma_v^2$. If `is_pos(m)` holds ($m > 0$) and `(g > m * ru) is True`, then $\varphi'(\sigma_v) = -g + m \sigma_v \le -g + m r_u < 0$ on $[0, r_u]$, so $\varphi(\sigma_v) \ge \varphi(r_u) = -g r_u + \frac{1}{2} m r_u^2$; if `is_pos(m)` holds otherwise, completing the square gives $\varphi(\sigma_v) = \frac{m}{2}(\sigma_v - g/m)^2 - \frac{g^2}{2m} \ge -\frac{g^2}{2m}$ for all $\sigma_v \in \mathbb{R}$. Else if `is_nonneg(f2)` holds, $b \ge 0$ gives $a d_v + \frac{1}{2} b d_v^2 \ge -g r_u$. Else if $m$ is finite and $m \le 0$, $\sigma_v^2 \le r_u^2$ gives $\varphi(\sigma_v) \ge -g r_u + \frac{1}{2} m r_u^2$. In all remaining (including non-finite) cases, `dlb` returns $f_1(\mathrm{rv}\cdot \mathrm{UNIT}) + (f_2 \mathrm{rv}^2 / 2)\cdot \mathrm{ZERO\_ONE}$, which encloses $a d_v + \frac{1}{2} b d_v^2$ directly since $d_v^2 = \theta r_v^2$ for some $\theta \in [0, 1] \subseteq \mathrm{ZERO\_ONE}$ (and stays non-finite when any input is non-finite, so `is_pos` returns `False`). Adding `f0` and the $y$-MVT ball gives a real number $L^* \le \widetilde{F}(v_*, y_*)$ contained in `lb`. In `certify_om_vse`, the chain rule gives $\partial_{x_s}\tilde{u} = -2(\Delta_\varepsilon - \Delta_\sigma) h_s / w_t$ and $\partial_{x_e}\tilde{u} = 2(\Delta_\varepsilon - \Delta_\sigma) h_e / w_t$ (and $0$ when $w_t = 0$). In either case, `is_pos(lb)` implies $F(z_*) = \widetilde{F}(z_*) > 0$. For `_certify_sig_2d`, direct ball evaluation on $B$ encloses $\widetilde{F}(z_*)$ directly. For `certify_scalar_diag_xx`, $x = v \in [-1, 1]$ reduces $\sum_p P_p(x) x^p$ to a single univariate polynomial with summed remainder.
- *Scalar 2D-Taylor + MVT (`certify_tail_scalar`), `_quad2_lin_lb`, and exact affine re-centering:* First, each stack entry carries a global subbox $[g_{\omega, l}, g_{\omega, h}] \times [g_{u, l}, g_{u, h}] \subseteq [0, 1]^2$, a local subbox $[o_l, o_h] \times [u_l, u_h]$, and a polynomial array $T_c$ such that a coordinatewise strictly increasing affine bijection $\Phi(s, t) = (\omega, u)$ maps $[o_l, o_h] \times [u_l, u_h]$ onto $[g_{\omega, l}, g_{\omega, h}] \times [g_{u, l}, g_{u, h}]$ and $T_c(s, t, x)$ encloses $T(\Phi(s, t), x)$: initially $\Phi = \mathrm{id}$ on $[0, 1]^2$; simultaneous exact-rational midpoint bisection of the local and global intervals preserves $\Phi$; and whenever an unaccepted subbox has local half-width $r_o \le 1/4$ or $r_u \le 1/4$, setting $g_{\omega, c} = (g_{\omega, l} + g_{\omega, h})/2$, $g_{r, \omega} = (g_{\omega, h} - g_{\omega, l})/2 > 0$, $g_{u, c} = (g_{u, l} + g_{u, h})/2$, $g_{r, u} = (g_{u, h} - g_{u, l})/2 > 0$, the binomial theorem gives, for any fixed real coefficient matrix $C^*$ of $T[p]$, $\sum_{j=0}^{n_u - 1} \sum_{i=0}^{n_o - 1} C^*_{j, i} (g_{\omega, c} + g_{r, \omega} s)^i (g_{u, c} + g_{r, u} t)^j = \sum_{b=0}^{n_u - 1} \sum_{a=0}^{n_o - 1} (M_u^* C^* M_o^*)_{b, a} s^a t^b$ with $(M_u^*)_{b, j} = \binom{j}{b} g_{u, c}^{j-b} g_{r, u}^b$ ($0 \le b \le j$, else $0$) and $(M_o^*)_{i, a} = \binom{i}{a} g_{\omega, c}^{i-a} g_{r, \omega}^a$ ($0 \le a \le i$, else $0$). Thus `_shift_oux_mats` (computing $M_u C M_o$ in `arb_mat` from the original `T`) encloses $T(\Phi_{\mathrm{new}}(s, t), x)$ on $(s, t) \in [-1, 1]^2$, and the remainder `rem` remains valid on $[0, 1]^2 \times [-1, 1]$. Next, expanding $\widetilde{F}(s, t, x_c)$ to order $2$ along the segment from $(o_c, u_c)$ to $(s_*, t_*)$ writes $\widetilde{F}(s_*, t_*, x_c) = \widetilde{F}(o_c, u_c, x_c) + Q(d_o, d_u)$ with $Q(d_o, d_u) := f_o d_o + f_u d_u + \frac{1}{2}(a d_o^2 + 2 b d_o d_u + c d_u^2)$, where $(f_o, f_u) = \nabla_{s, t}\widetilde{F}(o_c, u_c, x_c)$, $(a, b, c) = (\partial_s^2, \partial_s \partial_t, \partial_t^2)\widetilde{F}(\tilde{s}, \tilde{t}, x_c)$ for some $(\tilde{s}, \tilde{t}) \in O \times U$, and $\lvert d_o\rvert \le r_o$, $\lvert d_u\rvert \le r_u$. In `_quad2_lin_lb`, if any input is non-finite, the direct `UNIT`/`ZERO_ONE` enclosure is returned. Otherwise, with $r_{o, u} := \mathrm{ro}.\mathrm{abs\_upper}()$ and $r_{u, u} := \mathrm{ru}.\mathrm{abs\_upper}()$, up to three valid lower-bound balls are formed and one is chosen (choosing among valid lower-bound balls by comparing `.lower()`, or preferring a finite candidate over a non-finite one, preserves validity): (a) if `is_nonneg(foo)`, `is_nonneg(fuu)`, and `is_nonneg(foo * fuu - fou * fou)` hold, then $a d_o^2 + 2 b d_o d_u + c d_u^2 \ge 0$ (if $a = 0$ then $b = 0$; if $a > 0$ it equals $a(d_o + \frac{b}{a} d_u)^2 + \frac{ac - b^2}{a} d_u^2 \ge 0$), so $Q \ge -(\mathrm{fo}.\mathrm{abs\_upper}()\, r_{o, u} + \mathrm{fu}.\mathrm{abs\_upper}()\, r_{u, u})$; otherwise (b) applying `_quad1_lb` separately to $f_o d_o + \frac{1}{2} a d_o^2$ and $f_u d_u + \frac{1}{2} c d_u^2$ and subtracting $\mathrm{fou}.\mathrm{abs\_upper}()\, r_{o, u} r_{u, u} \ge \lvert b d_o d_u\rvert$; and (c) whenever `is_pos(fuu)` and $c_{\mathrm{lo}} := \mathrm{fuu}.\mathrm{lower}() > 0$, dividing the exact Schur-complement identity $2c Q = (c d_u + f_u + b d_o)^2 - f_u^2 + 2(c f_o - b f_u) d_o + (ac - b^2) d_o^2$ (verified in `verify.py` Stage 1g) by $2c > 0$ and dropping the square yields $Q \ge -\frac{f_u^2}{2c} + (f_o - \frac{b f_u}{c}) d_o + \frac{1}{2}(a - \frac{b^2}{c}) d_o^2 \ge -\frac{f_{u, u}^2}{2 c_{\mathrm{lo}}} + g_o^* d_o + \frac{1}{2} s_o' d_o^2$, where $f_{u, u} := \mathrm{fu}.\mathrm{abs\_upper}()$, $b_u := \mathrm{fou}.\mathrm{abs\_upper}()$, $g_o^* := f_o - b f_u / c \in \mathrm{fo} - (\mathrm{fou}\cdot \mathrm{fu})/\mathrm{fuu}$, and $s_o' := \mathrm{foo}.\mathrm{lower}() - b_u^2 / c_{\mathrm{lo}} \le a - b^2 / c$ (using $c \ge c_{\mathrm{lo}} > 0$ and $d_o^2 \ge 0$), then bounding $g_o^* d_o + \frac{1}{2} s_o' d_o^2$ by `_quad1_lb` (and symmetrically with $(o, u)$ swapped when `is_pos(foo)` and $\mathrm{foo}.\mathrm{lower}() > 0$). Finally, `certify_tail_scalar` only accepts after confirming `is_pos(f0 + qlb)` and, whenever $r_x > 0$ (noting that when `len(T) == 1`, $T$ is independent of $x$ so $x$ is fixed to $0$ with $r_x = 0$), adding the 1D MVT term $\partial_x T_c(O, U, X)\cdot (r_x \cdot \mathrm{UNIT})$ and re-checking `is_pos(lb)` (giving $L^* \le \widetilde{F}(s_*, t_*, x_*)$ with $L^* \in \mathrm{lb}$); the point-in-$(s, t)$ probe `fx0` at $(o_c, u_c, X)$ affects only the split-axis choice, never acceptance.
- *$2 \times 2$ positive definiteness (`certify_psd2_vse`, `certify_tail_psd2`, `_certify_iso_2d`):* For the fixed $z_* \in B$, choose fixed smooth representatives $\tilde{a}, \tilde{b}, \tilde{c}$ of the three matrix entries (with constant remainders $\rho_{11}^* \in r_{11}$, $\rho_{12}^* \in r_{12}$, $\rho_{22}^* \in r_{22}$, and $\rho_\sigma^* \in \mathrm{sig\_rem}$ in `_certify_iso_2d`, all retained wherever undifferentiated $\tilde{a}, \tilde{b}, \tilde{c}$, or $\tilde{s}_v$ enter the product-rule derivatives of $\tilde{d} := \tilde{a}\tilde{c} - \tilde{b}^2$ and of $p_e \tilde{a} + p_s \tilde{s}_v$, $p_e \tilde{b}$, $p_e \tilde{c}$). Applying the exact same 1D/2D Taylor + MVT lower-bound argument (including the shared affine re-centering of `T11`, `T12`, `T22` and deferred $(x_s, x_e)$-MVT step in `certify_tail_psd2`, whose point-in-$(s, t)$ derivative probe likewise affects only the split-axis choice, or 1st-order MVT in $(x_s, x_e)$ in `_certify_iso_2d`) to $\tilde{a}$ and $\tilde{d}$ proves $\tilde{a}(z_*) > 0$ and $\tilde{d}(z_*) = \tilde{a}(z_*)\tilde{c}(z_*) - \tilde{b}(z_*)^2 > 0$ whenever `is_pos(a_lb)` and `is_pos(det_lb)` hold. By Sylvester's criterion (completing the square: $a \xi_1^2 + 2 b \xi_1 \xi_2 + c \xi_2^2 = a(\xi_1 + \frac{b}{a}\xi_2)^2 + \frac{ac - b^2}{a}\xi_2^2 > 0$ for all $(\xi_1, \xi_2) \in \mathbb{R}^2 \setminus \{(0, 0)\}$), the matrix $M(z_*)$ is strictly positive definite. $\square$

### 6.3. Tile exclusion modes and exact rational coverage

Each certificate tile stores an integer vector $y \in \mathbb{Z}^N \setminus \{0\}$ (rescaled by the exact positive power of two $2^{-\mathrm{bit\_length}(\max \lvert y_i\rvert)} > 0$ in `_scale_y`, which does not change positivity), an odd derivative order $\Lambda \ge 3$, an integer tail cutoff $X_0 \ge 6$, a mode, and an exact rational box. For $\Delta$-intervals $[d_{\mathrm{lo}}, d_{\mathrm{hi}}]$ with $d_{\mathrm{lo}} > \mathrm{pole}$, `make_d_boxes` produces a finite chain of contiguous closed intervals $d_{\mathrm{lo}} = u_0 < u_1 < \dots < u_m = d_{\mathrm{hi}}$ (geometric ratio $r = 7/5$ for `_d0_spin_boxes`, giving $h/(D_0 - \mathrm{pole}) \le 1/6$; $r = 3/2$ for `_om_spin_boxes`, giving $h/(D_0 - \mathrm{pole}) \le 1/5$; rounding interior endpoints down to multiples of $1/64$ only when still exceeding $u_i + (u_i - \mathrm{pole})/5$, so termination and the ratio bound both hold). Hence $\bigcup_i [u_i, u_{i+1}] = [d_{\mathrm{lo}}, d_{\mathrm{hi}}]$ with zero gaps.

**Proposition 16 (Soundness of the four tile modes and Stage 2 coverage).**
*Suppose `verify.py` passes Stage 1, Stage 2, and Stage 3 on `certificates.json`. Let $\mathcal{T}$ satisfy (C1)–(C4).*
1. *(`sc_eeee` on $[e_1, e_2] \subset [1/2, 3)$.) No real unit-normalized non-identity scalar primary $\varepsilon$ satisfying the spectrum hypothesis of Proposition 2 can have $\Delta_\varepsilon \in [e_1, e_2]$.*
2. *(`sc_ssss` on $[s_1, s_2] \times [e_1, e_2]$ with $1/2 \le s_1 \le s_2$ and $1/2 \le e_1 \le e_2 \le 3$.) Assume (A1) and (A3), and let $\sigma$ be a real unit-normalized $\mathbb{Z}_2$-odd scalar primary with $\Delta_\sigma \in [s_1, s_2]$. If $e_2 = 3$ (a gap tile, with $e_1 > 1/2$), then $\sigma \times \sigma$ contains a non-identity $\mathbb{Z}_2$-even scalar primary $\varepsilon$ with $\lambda_{\sigma\sigma\varepsilon} \neq 0$ and $\Delta_\varepsilon \in (1/2, e_1)$ (in particular, $\Delta_\varepsilon \notin [e_1, 3)$). If $e_2 < 3$, then no such $\varepsilon$ can have $\Delta_\varepsilon \in [e_1, e_2]$.*
3. *(`mixed_noperm` and `mixed_perm` on $[s_1, s_2] \times [e_1, e_2]$ with $1/2 < s_1 \le s_2 \le 1 \le e_1 \le e_2 < 3$, $s_2 < e_1$, and $(e_2 - s_1)^2 \le 5/4$.) Assume (A1), (A2) (with $\Delta_\sigma \in [s_1, s_2]$), and (A3), and suppose $\mathcal{T}$ has a non-identity relevant $\mathbb{Z}_2$-even scalar primary $\varepsilon$ of dimension $\Delta_\varepsilon$. Then $\Delta_\varepsilon \notin [e_1, e_2]$.*
4. *(Stage 2 exact rational coverage.) The `sc_eeee` tiles cover $[1/2, 101/100]$; the `sc_ssss` gap tiles cover $W = [1/2, 1081/2000]$; and the union of all tile exclusion rectangles (interpreting an `sc_eeee` tile $[e_1, e_2]$ as $W \times [e_1, e_2]$) covers $(W \times [1/2, 3]) \setminus R_{\mathrm{inner}}$, including all four closed boundary edges of $R_{\mathrm{inner}}$.*

*Proof.*
(1) Suppose for contradiction that $\Delta_\varepsilon \in [e_1, e_2]$. Apply $y$ (with dual array $W_1(\Delta_\varepsilon)$) to the first equation of (3.13) for $\phi = \varepsilon$:
$$
0 = W_{1; 0, 0}(\Delta_\varepsilon) + \sum_{\mathcal{O} \neq \mathbf{1}} \lvert \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}\rvert^2 \langle W_1(\Delta_\varepsilon), g_{\mathcal{O}}^{0,0}\rangle,
$$
where every $\mathcal{O} \neq \mathbf{1}$ in the sum has even spin $\ell_{\mathcal{O}}$ and satisfies Lemma 4. Step 1 of `verify_tile_pre` proves $W_{1; 0, 0}(\Delta_\varepsilon) > 0$. For every $\mathcal{O}$ with $\Delta_{\mathcal{O}} \ge X_0$ (including all $\ell_{\mathcal{O}} \ge X_0 - 1$), Step 2 and Lemma 10(1) give $\langle W_1(\Delta_\varepsilon), g_{\mathcal{O}}^{0,0}\rangle > 0$. For even $\ell_{\mathcal{O}}$ with $2 \le \ell_{\mathcal{O}} \le X_0 - 2$ and $\Delta_{\mathcal{O}} \in [\ell_{\mathcal{O}} + 1, X_0]$, and for $\ell_{\mathcal{O}} = 0$ and $\Delta_{\mathcal{O}} \in [3, X_0]$, Step 4 and Lemma 15 give $(4r_*)^{-\Delta_{\mathcal{O}}} \langle W_1(\Delta_\varepsilon), g_{\mathcal{O}}^{0,0}\rangle > 0$. It remains to check scalars with $\Delta_{\mathcal{O}} < 3$, which by hypothesis have $\Delta_{\mathcal{O}} = \Delta_\varepsilon$. If $\Delta_\varepsilon = 1/2$, Lemma 5 gives $\lambda_{\varepsilon\varepsilon\mathcal{O}} = 0$, so no such scalar appears. If $\Delta_\varepsilon \in (1/2, 1]$ (with $e_1 < 1$), Step 3 checks $(2\Delta_\varepsilon - 1)(4r_*)^{-\Delta_\varepsilon} \langle W_1(\Delta_\varepsilon), g_{\Delta_\varepsilon, 0}^{0,0}\rangle > 0$, and since $2\Delta_\varepsilon - 1 > 0$, $\langle W_1(\Delta_\varepsilon), g_{\Delta_\varepsilon, 0}^{0,0}\rangle > 0$. If $\Delta_\varepsilon > 1$ (or $\Delta_\varepsilon = e_1 = 1$), Step 3 checks $(4r_*)^{-\Delta_\varepsilon} \langle W_1(\Delta_\varepsilon), g_{\Delta_\varepsilon, 0}^{0,0}\rangle > 0$ directly. Since the series converges absolutely (Proposition 9), the right-hand side is strictly positive, contradicting $0$.

(2) Apply $y$ to the first equation of (3.13) for $\sigma$ at $\Delta_\sigma \in [s_1, s_2]$. For a gap tile ($e_2 = 3$), Steps 1, 2, and 4 prove $W_{1; 0, 0}(\Delta_\sigma) > 0$ and $\langle W_1(\Delta_\sigma), g_{\mathcal{O}}^{0,0}\rangle > 0$ for every $\mathcal{O} \in \mathcal{S}_+ \setminus \{\mathbf{1}\}$ with $\ell_{\mathcal{O}} \ge 2$ or with $\ell_{\mathcal{O}} = 0$ and $\Delta_{\mathcal{O}} \ge e_1$ (clearing $2\Delta - 1 > 0$ on $[e_1, 1]$ if $e_1 < 1$, valid since $e_1 > 1/2$). Hence $\mathcal{S}_+$ must contain at least one non-identity scalar $\varepsilon$ with $\Delta_\varepsilon < e_1 \le 3$ and $\lambda_{\sigma\sigma\varepsilon} \neq 0$; by Lemma 4(1) and Lemma 5, $\Delta_\varepsilon \in (1/2, e_1)$. By (A3), $\varepsilon$ is the unique (up to scalar multiple) non-identity relevant $\mathbb{Z}_2$-even scalar, so $\Delta_\varepsilon \notin [e_1, 3)$. For $e_2 < 3$, if $\Delta_\varepsilon \in [e_1, e_2]$, then $\Delta_\varepsilon = 1/2$ is excluded by Lemma 5 (since $\lambda_{\sigma\sigma\varepsilon} \neq 0$), and $\Delta_\varepsilon \in (\max(1/2, e_1), e_2]$ (or $[e_1, e_2]$ if $e_1 > 1/2$) is certified positive in Step 3 while all other scalars in $\mathcal{S}_+ \setminus \{\mathbf{1}\}$ satisfy $\Delta \ge 3$ by (A3) and are certified positive in Steps 2 and 4, giving the same contradiction.

(3) Choose $\sigma$ and $\varepsilon$ real and unit-normalized (Section 2.1), and suppose for contradiction that $(\Delta_\sigma, \Delta_\varepsilon) \in [s_1, s_2] \times [e_1, e_2]$. Since $s_2 < e_1$, $\delta = \Delta_\sigma - \Delta_\varepsilon < 0$ is nonzero, and $s = \delta^2 \le (e_2 - s_1)^2 \le 5/4$. Split $y = (y_1, y_2, y_3, y_4, y_5)$ and form $W_1(\Delta_\sigma)$, $W_2(\Delta_\varepsilon)$, $W_3(\bar{\Delta})$, $W_{45}^+(\bar{\Delta}) = \frac{1}{2}(W_4 + W_5)$, $W_{45}^-(\bar{\Delta}) = W_4 - W_5$. Taking the linear combination of the five absolutely convergent equations in (3.13) weighted by $y_1, \dots, y_5$ (noting $\langle W_4 + W_5, g\rangle = 2\langle W_{45}^+, g\rangle$ and $g_{\mathbf{1}}^{0,0} \equiv 1$) yields
$$
0 = \mathrm{Id}(\Delta_\sigma, \Delta_\varepsilon)
  + \sum_{\mathcal{O} \in \mathcal{S}_+ \setminus \{\mathbf{1}\}} \operatorname{Tr}\bigl(L_{\mathcal{O}} M_+(\mathcal{O})\bigr)
  + \sum_{\mathcal{O} \in \mathcal{S}_-} p_{\mathcal{O}}\, V_-(\mathcal{O}),
\tag{6.1}
$$
where $\mathrm{Id} = W_{1; 0, 0}(\Delta_\sigma) + W_{2; 0, 0}(\Delta_\varepsilon) + 2 W_{45; 0, 0}^+(\bar{\Delta})$, and $M_+(\mathcal{O}), V_-(\mathcal{O})$ are as in Lemma 10.
- *Identity:* Step 1 certifies $\mathrm{Id}(\Delta_\sigma, \Delta_\varepsilon) > 0$ on the tile by interval bisection.
- *Isolated $(\varepsilon, \sigma)$:* By (A2) and (A3), the only possible scalars with $\Delta < 3$ in $\mathcal{S}_+ \setminus \{\mathbf{1}\}$ and $\mathcal{S}_-$ are $\varepsilon$ and $\sigma$ (with $\lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon} \in \mathbb{R}$ and $p_\sigma = \lambda_{\sigma\sigma\varepsilon}^2$ by Lemma 7). In `mixed_noperm`, Step 2 certifies $(4r_*)^{-\Delta_\varepsilon} M_+(\varepsilon) \succ 0$ and $(2\Delta_\sigma - 1)(4r_*)^{-\Delta_\sigma} V_-(\sigma) > 0$; since $2\Delta_\sigma - 1 \ge 2s_1 - 1 > 0$, both $\operatorname{Tr}(L_\varepsilon M_+(\varepsilon)) \ge 0$ and $p_\sigma V_-(\sigma) \ge 0$. In `mixed_perm`, the combined contribution equals $v_\varepsilon^T \bigl(M_+(\varepsilon) + \mathrm{diag}(V_-(\sigma), 0)\bigr) v_\varepsilon$ with $v_\varepsilon := (\lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon})^T \in \mathbb{R}^2$ (valid even if $\varepsilon \notin \mathcal{S}_+$ or $\sigma \notin \mathcal{S}_-$, since then the corresponding coupling vanishes); multiplying the matrix by $2\Delta_\sigma - 1 > 0$ gives $(2\Delta_\sigma - 1)(4r_*)^{\Delta_\varepsilon} \widehat{M}_+(\Delta_\varepsilon, 0) + \mathrm{diag}\bigl((4r_*)^{\Delta_\sigma} \widehat{W}_-(\Delta_\sigma, 0), 0\bigr)$, where $\widehat{M}_+(\Delta_\varepsilon, 0) := (4r_*)^{-\Delta_\varepsilon} M_+(\varepsilon)$ and $\widehat{W}_-(\Delta_\sigma, 0) := (2\Delta_\sigma - 1)(4r_*)^{-\Delta_\sigma} V_-(\sigma)$ are the rescaled quantities enclosed by `build_block_d0_tm1` and `build_block_mixed_tm2` (`clear_pole=True`); Step 2 certifies this matrix strictly positive definite via `_certify_iso_2d`, so the combined contribution is $\ge 0$.
- *Tail ($\Delta_{\mathcal{O}} \ge X_0$, including all $\ell_{\mathcal{O}} \ge X_0 - 1$):* Step 3 and Lemma 10(2)–(3) give $\operatorname{Tr}(L_{\mathcal{O}} M_+(\mathcal{O})) \ge 0$ for $\mathcal{O} \in \mathcal{S}_+$ and $V_-(\mathcal{O}) > 0$ for $\mathcal{O} \in \mathcal{S}_-$.
- *$\mathcal{S}_+$ continuum ($\Delta_{\mathcal{O}} < X_0$, $\mathcal{O} \neq \mathbf{1}, \varepsilon$):* Every such $\mathcal{O}$ has even spin $\ell$ with $0 \le \ell \le X_0 - 2$ and $\Delta \in [3, X_0]$ ($\ell = 0$) or $\Delta \in [\ell + 1, X_0]$ ($\ell \ge 2$). Step 4 certifies $(4r_*)^{-\Delta} M_+(\mathcal{O}) \succ 0$ on every box of `_d0_spin_boxes`, so $\operatorname{Tr}(L_{\mathcal{O}} M_+(\mathcal{O})) \ge 0$.
- *$\mathcal{S}_-$ continuum ($\Delta_{\mathcal{O}} < X_0$, $\mathcal{O} \neq \sigma$):* Every such $\mathcal{O}$ has spin $\ell \in \{0, 1, \dots, X_0 - 2\}$. If $\ell = 0$, then $\Delta \in [3, X_0]$ by (A2), and `verify_om_group` certifies $(4r_*)^{-\Delta} V_-(\mathcal{O}) > 0$. If $\ell \ge 1$, then $\Delta \ge \ell + 1$ by Lemma 4(2), and $\Delta = \ell + 1$ ($\tau = 1$) cannot lie in $\mathcal{S}_-$ by Lemma 6 because $\delta \neq 0$; hence $\Delta \in (\ell + 1, X_0]$ and $\tau - 1 > 0$. `verify_om_group` certifies $(\tau - 1)(4r_*)^{-\Delta} V_-(\mathcal{O}) > 0$ on every box of `_om_spin_boxes` (covering $[\ell + 1, X_0]$), so $V_-(\mathcal{O}) > 0$ and $p_{\mathcal{O}} V_-(\mathcal{O}) \ge 0$. (Moreover, `main()` checks `tid in om_done` for every tile before printing `PASS`.)

Hence the right-hand side of (6.1) is strictly positive, a contradiction.

(4) Stage 2 parses `certificates.json` rejecting floating-point tokens, JSON constants (`NaN`, `Infinity`), duplicate object keys, unexpected keys, booleans masquerading as integers, malformed rational/integer strings (via `\A...\Z`-anchored `fullmatch`, rejecting trailing newlines), and duplicate tile IDs, and checks all preconditions in exact `Fraction` arithmetic. Stage 2e verifies $W = [1/2, 1081/2000]$, $R_{\mathrm{inner}} = (5179/10000, 2593/5000) \times (1409/1000, 2831/2000)$, and $I_{s, 2} - I_{s, 1} = 7/10000 < 1/1000$ (and `main()` also checks the exact Corollary 3 endpoints and five-decimal $\nu$ inequalities via `require`), and Stage 2 checks `gap_eps_prime == gap_sig_prime == 3`. Stages 2a and 2d sweep sorted closed intervals to verify $[W_1, W_2] \subseteq \bigcup_{\text{gap}} [s_1, s_2]$ and $[1/2, 101/100] \subseteq \bigcup_{\text{eeee}} [e_1, e_2]$. Stage 2b forms the sorted coordinate-compressed grids $W_1 = x_0 < \dots < x_P = W_2$ and $1/2 = y_0 < \dots < y_Q = 3$ containing all endpoints of $W$, $[1/2, 3]$, $R_{\mathrm{inner}}$, and all clipped tile rectangles, and verifies that every elementary closed cell $[x_i, x_{i+1}] \times [y_j, y_{j+1}]$ not contained in $\overline{R_{\mathrm{inner}}}$ lies inside at least one tile rectangle. Since $W_1 < I_{s,1} < I_{s,2} < W_2$ and $1/2 < I_{e,1} < I_{e,2} < 3$, every point $(x, y) \in (W \times [1/2, 3]) \setminus R_{\mathrm{inner}}$ (including every point of $\partial R_{\mathrm{inner}}$, which belongs to an adjacent exterior cell) lies in such an elementary cell; Stage 2c also checks every elementary segment of all four closed edges of $\partial R_{\mathrm{inner}}$ directly against a covering tile rectangle (with $y > 1/2$). $\square$

### 6.4. Proofs of Proposition 2, Theorem 1, and Corollary 3

*Proof of Proposition 2.* By Lemma 4(1), $\Delta_\varepsilon \ge 1/2$. Rescaling $\varepsilon$ to be unit-normalized (Section 2.1) leaves $\Delta_\varepsilon$ and the vanishing/nonvanishing of OPE coefficients unchanged. By Proposition 16(1) and (4), the certified `sc_eeee` tiles exclude every $\Delta_\varepsilon \in [1/2, 101/100]$ (including $\Delta_\varepsilon = 1/2$). Therefore $\Delta_\varepsilon > 101/100$. $\square$

*Proof of Theorem 1.* Choose $\sigma$ real and unit-normalized (Section 2.1), with $\Delta_\sigma \in W = [1/2, 1081/2000]$. By Proposition 16(4), some certified `sc_ssss` gap tile $[s_1, s_2] \times [e_1, 3]$ satisfies $\Delta_\sigma \in [s_1, s_2]$. By Proposition 16(2) and (A3), $\mathcal{T}$ contains a unique (up to nonzero scalar multiple) non-identity relevant $\mathbb{Z}_2$-even scalar primary $\varepsilon$, with $\Delta_\varepsilon \in (1/2, e_1) \subset (1/2, 3)$ and $\lambda_{\sigma\sigma\varepsilon} \neq 0$. Choosing $\varepsilon$ real and unit-normalized, Lemma 7(2) gives $\lambda_{\sigma\sigma\varepsilon} \in \mathbb{R} \setminus \{0\}$; replacing $\varepsilon$ by $-\varepsilon$ if necessary fixes $\lambda_{\sigma\sigma\varepsilon} > 0$ uniquely. This proves part (1).

For part (2), since $\varepsilon$ is $\mathbb{Z}_2$-even, every primary in $\varepsilon \times \varepsilon$ is $\mathbb{Z}_2$-even, so by (A3) every non-identity scalar primary appearing in $\varepsilon \times \varepsilon$ either is a scalar multiple of $\varepsilon$ (dimension $\Delta_\varepsilon$) or has dimension $\Delta \ge 3$. Thus Proposition 2 applies and gives $\Delta_\varepsilon > 101/100$ (in particular, for $\Delta_\sigma \in [1/2, 25001/50000]$, the gap tile `ssss_01` gives $\Delta_\varepsilon < 101/100$, immediately contradicting $\Delta_\varepsilon > 101/100$ and excluding $\Delta_\sigma = 1/2$ without any mixed tile). Now suppose $(\Delta_\sigma, \Delta_\varepsilon) \notin R_{\mathrm{inner}}$. Since $(\Delta_\sigma, \Delta_\varepsilon) \in W \times (101/100, 3) \subset W \times [1/2, 3]$, Proposition 16(4) provides a certified tile whose rectangle contains $(\Delta_\sigma, \Delta_\varepsilon)$. It cannot be an `sc_eeee` tile (since those are excluded by Proposition 16(1)), an `sc_ssss` tile (excluded by Proposition 16(2)), or a `mixed_noperm`/`mixed_perm` tile (excluded by Proposition 16(3)). This contradiction proves $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{inner}}$. (When spatial parity is assumed as in Remark 1.1, the parity-selection argument at the end of Section 2.2 shows that every scalar in $\sigma \times \sigma$ and $\varepsilon \times \varepsilon$ has parity $+1$ and every scalar in $\varepsilon \times \sigma$ has parity $p_\sigma$, so the identical proof applies under the weakened (A2)–(A3), with uniqueness of $\varepsilon$ in part (1) holding among parity-even non-identity relevant $\mathbb{Z}_2$-even scalar primaries.) $\square$

*Proof of Corollary 3.* By Theorem 1, $5179/10000 < \Delta_\sigma < 2593/5000$ and $1409/1000 < \Delta_\varepsilon < 2831/2000$. Since $\Delta_\sigma \mapsto 2\Delta_\sigma - 1$ is strictly increasing, $\eta \in (2 \cdot \frac{5179}{10000} - 1, 2 \cdot \frac{2593}{5000} - 1) = (\frac{179}{5000}, \frac{93}{2500}) = (0.0358, 0.0372)$. Since $3 - \Delta_\varepsilon \in (\frac{3169}{2000}, \frac{1591}{1000}) \subset (0, \infty)$ and $x \mapsto 1/x$ is strictly decreasing on $(0, \infty)$, $\nu \in (\frac{1000}{1591}, \frac{2000}{3169})$. Finally, $1000 \cdot 100000 = 100000000 > 99999123 = 62853 \cdot 1591$ and $2000 \cdot 100000 = 200000000 < 200001928 = 63112 \cdot 3169$, so $(\frac{1000}{1591}, \frac{2000}{3169}) \subset (0.62853, 0.63112)$. $\square$

### 6.5. Certified tile inventory

The certificate file `certificates.json` (602627 bytes, SHA-256 `460eb073d019eff8fd8701cc7283f2ad6a7513d470380af9fc3db1b8e441a9e1`) contains 181 exact integer-vector functionals (8 `sc_eeee`, 49 `sc_ssss` gap, 2 `mixed_noperm`, 122 `mixed_perm`; breakdown: 2 `mixed_noperm` at $(\Lambda, X_0) = (11, 32)$; 82 `mixed_perm` at $(\Lambda, X_0) = (11, 32)$; 40 `mixed_perm` at $(\Lambda, X_0) = (15, 40)$; 5 `sc_eeee` at $(\Lambda, X_0) = (11, 32)$; 3 `sc_eeee` at $(\Lambda, X_0) = (15, 40)$; 3 `sc_ssss` at $(\Lambda, X_0) = (11, 32)$; 23 `sc_ssss` at $(\Lambda, X_0) = (15, 40)$; 15 `sc_ssss` at $(\Lambda, X_0) = (19, 48)$; 8 `sc_ssss` at $(\Lambda, X_0) = (23, 56)$; every `sc_ssss` tile has $e_2 = 3$, giving 49 gap tiles covering $W$; maximum coefficient bit-length 101 bits). Stage 2 checks 5160 coordinate-compressed exterior cells plus all four closed boundary edges of $R_{\mathrm{inner}}$. Note that 4 tiles (`ssss_30`, `ssss_31`, `ssss_32`, `mixp_59`) also protrude into portions of the open rectangle $R_{\mathrm{inner}}$, which is strictly stronger than needed for Theorem 1; none contains the numerical 3D Ising benchmark point $(0.518148806, 1.41262528)$. Below is the complete, untruncated inventory of all 181 tiles and their exact branch-and-bound box-evaluation counts (including re-centered tail-box evaluations) recorded in `check_output.txt` (summing to 527149).

| # | ID | Mode | $\Lambda$ | $X_0$ | Exact rational box | Boxes |
|---|---|---|---|---|---|---|
| 1 | `eeee_01` | `sc_eeee` | 11 | 32 | $\Delta_\varepsilon \in [1/2,\, 3/5]$ | 315 |
| 2 | `eeee_02` | `sc_eeee` | 11 | 32 | $\Delta_\varepsilon \in [3/5,\, 4/5]$ | 421 |
| 3 | `eeee_03` | `sc_eeee` | 11 | 32 | $\Delta_\varepsilon \in [4/5,\, 17/20]$ | 276 |
| 4 | `eeee_04` | `sc_eeee` | 11 | 32 | $\Delta_\varepsilon \in [17/20,\, 9/10]$ | 306 |
| 5 | `eeee_05` | `sc_eeee` | 11 | 32 | $\Delta_\varepsilon \in [9/10,\, 19/20]$ | 360 |
| 6 | `eeee_06` | `sc_eeee` | 15 | 40 | $\Delta_\varepsilon \in [19/20,\, 49/50]$ | 670 |
| 7 | `eeee_07` | `sc_eeee` | 15 | 40 | $\Delta_\varepsilon \in [49/50,\, 1]$ | 704 |
| 8 | `eeee_08` | `sc_eeee` | 15 | 40 | $\Delta_\varepsilon \in [1,\, 101/100]$ | 931 |
| 9 | `ssss_01` | `sc_ssss` | 11 | 32 | $[1/2,\, 25001/50000] \times [101/100,\, 3]$ | 444 |
| 10 | `ssss_02` | `sc_ssss` | 11 | 32 | $[25001/50000,\, 101/200] \times [5/4,\, 3]$ | 334 |
| 11 | `ssss_03` | `sc_ssss` | 15 | 40 | $[101/200,\, 51/100] \times [133/100,\, 3]$ | 655 |
| 12 | `ssss_04` | `sc_ssss` | 11 | 32 | $[101/200,\, 103/200] \times [7/5,\, 3]$ | 482 |
| 13 | `ssss_05` | `sc_ssss` | 15 | 40 | $[103/200,\, 517/1000] \times [281/200,\, 3]$ | 693 |
| 14 | `ssss_06` | `sc_ssss` | 15 | 40 | $[129/250,\, 1033/2000] \times [7/5,\, 3]$ | 663 |
| 15 | `ssss_07` | `sc_ssss` | 15 | 40 | $[1033/2000,\, 517/1000] \times [7/5,\, 3]$ | 1156 |
| 16 | `ssss_08` | `sc_ssss` | 15 | 40 | $[517/1000,\, 13/25] \times [287/200,\, 3]$ | 749 |
| 17 | `ssss_09` | `sc_ssss` | 15 | 40 | $[13/25,\, 261/500] \times [287/200,\, 3]$ | 930 |
| 18 | `ssss_10` | `sc_ssss` | 15 | 40 | $[261/500,\, 2089/4000] \times [2869/2000,\, 3]$ | 892 |
| 19 | `ssss_11` | `sc_ssss` | 15 | 40 | $[2089/4000,\, 209/400] \times [2869/2000,\, 3]$ | 930 |
| 20 | `ssss_12` | `sc_ssss` | 15 | 40 | $[209/400,\, 2091/4000] \times [359/250,\, 3]$ | 902 |
| 21 | `ssss_13` | `sc_ssss` | 15 | 40 | $[209/400,\, 523/1000] \times [1437/1000,\, 3]$ | 970 |
| 22 | `ssss_14` | `sc_ssss` | 15 | 40 | $[523/1000,\, 1047/2000] \times [1439/1000,\, 3]$ | 984 |
| 23 | `ssss_15` | `sc_ssss` | 15 | 40 | $[523/1000,\, 131/250] \times [1441/1000,\, 3]$ | 1019 |
| 24 | `ssss_16` | `sc_ssss` | 15 | 40 | $[131/250,\, 1049/2000] \times [1443/1000,\, 3]$ | 1126 |
| 25 | `ssss_17` | `sc_ssss` | 15 | 40 | $[131/250,\, 21/40] \times [361/250,\, 3]$ | 1039 |
| 26 | `ssss_18` | `sc_ssss` | 15 | 40 | $[21/40,\, 421/800] \times [29/20,\, 3]$ | 999 |
| 27 | `ssss_19` | `sc_ssss` | 15 | 40 | $[21/40,\, 211/400] \times [291/200,\, 3]$ | 987 |
| 28 | `ssss_20` | `sc_ssss` | 15 | 40 | $[211/400,\, 423/800] \times [729/500,\, 3]$ | 1020 |
| 29 | `ssss_21` | `sc_ssss` | 15 | 40 | $[211/400,\, 53/100] \times [731/500,\, 3]$ | 1081 |
| 30 | `ssss_22` | `sc_ssss` | 15 | 40 | $[53/100,\, 213/400] \times [147/100,\, 3]$ | 1045 |
| 31 | `ssss_23` | `sc_ssss` | 15 | 40 | $[213/400,\, 107/200] \times [37/25,\, 3]$ | 983 |
| 32 | `ssss_24` | `sc_ssss` | 15 | 40 | $[107/200,\, 43/80] \times [149/100,\, 3]$ | 925 |
| 33 | `ssss_25` | `sc_ssss` | 15 | 40 | $[43/80,\, 539/1000] \times [299/200,\, 3]$ | 946 |
| 34 | `ssss_26` | `sc_ssss` | 15 | 40 | $[539/1000,\, 1081/2000] \times [299/200,\, 3]$ | 986 |
| 35 | `mixn_01` | `mixed_noperm` | 11 | 32 | $[25001/50000,\, 101/200] \times [101/100,\, 28/25]$ | 3117 |
| 36 | `mixn_02` | `mixed_noperm` | 11 | 32 | $[25001/50000,\, 101/200] \times [28/25,\, 5/4]$ | 5482 |
| 37 | `mixp_01` | `mixed_perm` | 11 | 32 | $[101/200,\, 103/200] \times [61/50,\, 133/100]$ | 6555 |
| 38 | `mixp_02` | `mixed_perm` | 11 | 32 | $[101/200,\, 13/25] \times [101/100,\, 28/25]$ | 3277 |
| 39 | `mixp_03` | `mixed_perm` | 11 | 32 | $[101/200,\, 13/25] \times [28/25,\, 61/50]$ | 4171 |
| 40 | `mixp_04` | `mixed_perm` | 11 | 32 | $[51/100,\, 103/200] \times [133/100,\, 7/5]$ | 8278 |
| 41 | `mixp_05` | `mixed_perm` | 11 | 32 | $[103/200,\, 129/250] \times [277/200,\, 279/200]$ | 2862 |
| 42 | `mixp_06` | `mixed_perm` | 11 | 32 | $[103/200,\, 129/250] \times [279/200,\, 281/200]$ | 1869 |
| 43 | `mixp_07` | `mixed_perm` | 11 | 32 | $[103/200,\, 13/25] \times [34/25,\, 277/200]$ | 4923 |
| 44 | `mixp_08` | `mixed_perm` | 11 | 32 | $[103/200,\, 21/40] \times [13/10,\, 34/25]$ | 7507 |
| 45 | `mixp_09` | `mixed_perm` | 11 | 32 | $[103/200,\, 1081/2000] \times [61/50,\, 13/10]$ | 4465 |
| 46 | `mixp_10` | `mixed_perm` | 11 | 32 | $[129/250,\, 1033/2000] \times [279/200,\, 7/5]$ | 1989 |
| 47 | `mixp_11` | `mixed_perm` | 11 | 32 | $[129/250,\, 517/1000] \times [277/200,\, 139/100]$ | 2533 |
| 48 | `mixp_12` | `mixed_perm` | 11 | 32 | $[129/250,\, 517/1000] \times [139/100,\, 557/400]$ | 2296 |
| 49 | `mixp_13` | `mixed_perm` | 11 | 32 | $[129/250,\, 517/1000] \times [557/400,\, 279/200]$ | 2516 |
| 50 | `mixp_14` | `mixed_perm` | 11 | 32 | $[1033/2000,\, 517/1000] \times [279/200,\, 559/400]$ | 2542 |
| 51 | `mixp_15` | `mixed_perm` | 11 | 32 | $[1033/2000,\, 517/1000] \times [559/400,\, 7/5]$ | 2982 |
| 52 | `mixp_16` | `mixed_perm` | 11 | 32 | $[517/1000,\, 261/500] \times [277/200,\, 279/200]$ | 4104 |
| 53 | `mixp_17` | `mixed_perm` | 11 | 32 | $[13/25,\, 21/40] \times [34/25,\, 277/200]$ | 3475 |
| 54 | `mixp_18` | `mixed_perm` | 11 | 32 | $[13/25,\, 1081/2000] \times [101/100,\, 28/25]$ | 3350 |
| 55 | `mixp_19` | `mixed_perm` | 11 | 32 | $[13/25,\, 1081/2000] \times [28/25,\, 61/50]$ | 3224 |
| 56 | `mixp_20` | `mixed_perm` | 11 | 32 | $[261/500,\, 209/400] \times [143/100,\, 2863/2000]$ | 2184 |
| 57 | `mixp_21` | `mixed_perm` | 11 | 32 | $[261/500,\, 209/400] \times [2863/2000,\, 1433/1000]$ | 2025 |
| 58 | `mixp_22` | `mixed_perm` | 11 | 32 | $[261/500,\, 209/400] \times [1433/1000,\, 2869/2000]$ | 2415 |
| 59 | `mixp_23` | `mixed_perm` | 11 | 32 | $[261/500,\, 21/40] \times [277/200,\, 283/200]$ | 4388 |
| 60 | `mixp_24` | `mixed_perm` | 11 | 32 | $[261/500,\, 21/40] \times [283/200,\, 143/100]$ | 4939 |
| 61 | `mixp_25` | `mixed_perm` | 11 | 32 | $[209/400,\, 2091/4000] \times [143/100,\, 717/500]$ | 2482 |
| 62 | `mixp_26` | `mixed_perm` | 11 | 32 | $[209/400,\, 2091/4000] \times [717/500,\, 359/250]$ | 2306 |
| 63 | `mixp_27` | `mixed_perm` | 11 | 32 | $[2091/4000,\, 21/40] \times [143/100,\, 717/500]$ | 3113 |
| 64 | `mixp_28` | `mixed_perm` | 11 | 32 | $[2091/4000,\, 21/40] \times [717/500,\, 1437/1000]$ | 3133 |
| 65 | `mixp_29` | `mixed_perm` | 11 | 32 | $[523/1000,\, 21/40] \times [1437/1000,\, 1439/1000]$ | 3271 |
| 66 | `mixp_30` | `mixed_perm` | 11 | 32 | $[1047/2000,\, 21/40] \times [1439/1000,\, 1441/1000]$ | 2512 |
| 67 | `mixp_31` | `mixed_perm` | 11 | 32 | $[131/250,\, 21/40] \times [1441/1000,\, 1443/1000]$ | 2386 |
| 68 | `mixp_32` | `mixed_perm` | 11 | 32 | $[1049/2000,\, 21/40] \times [1443/1000,\, 361/250]$ | 2006 |
| 69 | `mixp_33` | `mixed_perm` | 11 | 32 | $[21/40,\, 421/800] \times [36/25,\, 289/200]$ | 2994 |
| 70 | `mixp_34` | `mixed_perm` | 11 | 32 | $[21/40,\, 421/800] \times [289/200,\, 29/20]$ | 3742 |
| 71 | `mixp_35` | `mixed_perm` | 11 | 32 | $[21/40,\, 211/400] \times [143/100,\, 36/25]$ | 3405 |
| 72 | `mixp_36` | `mixed_perm` | 11 | 32 | $[21/40,\, 107/200] \times [69/50,\, 143/100]$ | 6693 |
| 73 | `mixp_37` | `mixed_perm` | 11 | 32 | $[21/40,\, 1081/2000] \times [13/10,\, 69/50]$ | 6297 |
| 74 | `mixp_38` | `mixed_perm` | 11 | 32 | $[421/800,\, 211/400] \times [36/25,\, 29/20]$ | 3705 |
| 75 | `mixp_39` | `mixed_perm` | 11 | 32 | $[421/800,\, 211/400] \times [29/20,\, 291/200]$ | 3374 |
| 76 | `mixp_40` | `mixed_perm` | 11 | 32 | $[211/400,\, 423/800] \times [182/125,\, 729/500]$ | 2115 |
| 77 | `mixp_41` | `mixed_perm` | 11 | 32 | $[211/400,\, 53/100] \times [143/100,\, 29/20]$ | 3498 |
| 78 | `mixp_42` | `mixed_perm` | 11 | 32 | $[211/400,\, 53/100] \times [29/20,\, 182/125]$ | 3291 |
| 79 | `mixp_43` | `mixed_perm` | 11 | 32 | $[423/800,\, 53/100] \times [182/125,\, 731/500]$ | 3105 |
| 80 | `mixp_44` | `mixed_perm` | 11 | 32 | $[53/100,\, 213/400] \times [73/50,\, 147/100]$ | 4812 |
| 81 | `mixp_45` | `mixed_perm` | 11 | 32 | $[53/100,\, 107/200] \times [143/100,\, 73/50]$ | 5096 |
| 82 | `mixp_46` | `mixed_perm` | 11 | 32 | $[213/400,\, 107/200] \times [73/50,\, 37/25]$ | 4910 |
| 83 | `mixp_47` | `mixed_perm` | 11 | 32 | $[107/200,\, 43/80] \times [297/200,\, 149/100]$ | 3503 |
| 84 | `mixp_48` | `mixed_perm` | 11 | 32 | $[107/200,\, 1081/2000] \times [69/50,\, 36/25]$ | 6294 |
| 85 | `mixp_49` | `mixed_perm` | 11 | 32 | $[107/200,\, 1081/2000] \times [36/25,\, 147/100]$ | 4818 |
| 86 | `mixp_50` | `mixed_perm` | 11 | 32 | $[107/200,\, 1081/2000] \times [147/100,\, 297/200]$ | 4388 |
| 87 | `mixp_51` | `mixed_perm` | 11 | 32 | $[43/80,\, 1081/2000] \times [297/200,\, 299/200]$ | 3962 |
| 88 | `ssss_27` | `sc_ssss` | 19 | 48 | $[517/1000,\, 207/400] \times [2811/2000,\, 3]$ | 1306 |
| 89 | `ssss_28` | `sc_ssss` | 19 | 48 | $[207/400,\, 5177/10000] \times [563/400,\, 3]$ | 1312 |
| 90 | `ssss_29` | `sc_ssss` | 19 | 48 | $[5177/10000,\, 5179/10000] \times [7051/5000,\, 3]$ | 1337 |
| 91 | `ssss_30` | `sc_ssss` | 19 | 48 | $[5179/10000,\, 259/500] \times [2823/2000,\, 3]$ | 1262 |
| 92 | `ssss_31` | `sc_ssss` | 19 | 48 | $[259/500,\, 5183/10000] \times [2829/2000,\, 3]$ | 1500 |
| 93 | `ssss_32` | `sc_ssss` | 23 | 56 | $[5183/10000,\, 1037/2000] \times [283/200,\, 3]$ | 2398 |
| 94 | `ssss_33` | `sc_ssss` | 23 | 56 | $[1037/2000,\, 2593/5000] \times [2831/2000,\, 3]$ | 2069 |
| 95 | `ssss_34` | `sc_ssss` | 23 | 56 | $[2593/5000,\, 4149/8000] \times [7077/5000,\, 3]$ | 2284 |
| 96 | `ssss_35` | `sc_ssss` | 23 | 56 | $[4149/8000,\, 10373/20000] \times [28311/20000,\, 3]$ | 2058 |
| 97 | `ssss_36` | `sc_ssss` | 23 | 56 | $[10373/20000,\, 5187/10000] \times [14159/10000,\, 3]$ | 1908 |
| 98 | `ssss_37` | `sc_ssss` | 23 | 56 | $[5187/10000,\, 1297/2500] \times [14163/10000,\, 3]$ | 1952 |
| 99 | `ssss_38` | `sc_ssss` | 23 | 56 | $[1297/2500,\, 519/1000] \times [1417/1000,\, 3]$ | 2046 |
| 100 | `ssss_39` | `sc_ssss` | 23 | 56 | $[519/1000,\, 649/1250] \times [709/500,\, 3]$ | 1985 |
| 101 | `ssss_40` | `sc_ssss` | 19 | 48 | $[519/1000,\, 1039/2000] \times [2841/2000,\, 3]$ | 1448 |
| 102 | `ssss_41` | `sc_ssss` | 19 | 48 | $[649/1250,\, 10387/20000] \times [7099/5000,\, 3]$ | 1329 |
| 103 | `ssss_42` | `sc_ssss` | 19 | 48 | $[1039/2000,\, 2079/4000] \times [2843/2000,\, 3]$ | 1293 |
| 104 | `ssss_43` | `sc_ssss` | 19 | 48 | $[1039/2000,\, 13/25] \times [569/400,\, 3]$ | 1402 |
| 105 | `ssss_44` | `sc_ssss` | 19 | 48 | $[13/25,\, 2081/4000] \times [7119/5000,\, 3]$ | 1248 |
| 106 | `ssss_45` | `sc_ssss` | 19 | 48 | $[13/25,\, 1041/2000] \times [57/40,\, 3]$ | 1239 |
| 107 | `ssss_46` | `sc_ssss` | 19 | 48 | $[1041/2000,\, 2083/4000] \times [713/500,\, 3]$ | 1277 |
| 108 | `ssss_47` | `sc_ssss` | 19 | 48 | $[1041/2000,\, 521/1000] \times [1427/1000,\, 3]$ | 1357 |
| 109 | `ssss_48` | `sc_ssss` | 19 | 48 | $[521/1000,\, 1043/2000] \times [893/625,\, 3]$ | 1320 |
| 110 | `ssss_49` | `sc_ssss` | 19 | 48 | $[1043/2000,\, 261/500] \times [2861/2000,\, 3]$ | 1281 |
| 111 | `mixp_52` | `mixed_perm` | 11 | 32 | $[517/1000,\, 5173/10000] \times [1123/800,\, 2811/2000]$ | 1939 |
| 112 | `mixp_53` | `mixed_perm` | 11 | 32 | $[517/1000,\, 8277/16000] \times [279/200,\, 1399/1000]$ | 3157 |
| 113 | `mixp_54` | `mixed_perm` | 11 | 32 | $[8277/16000,\, 4141/8000] \times [279/200,\, 1399/1000]$ | 2405 |
| 114 | `mixp_55` | `mixed_perm` | 11 | 32 | $[4141/8000,\, 2073/4000] \times [279/200,\, 1399/1000]$ | 2421 |
| 115 | `mixp_56` | `mixed_perm` | 11 | 32 | $[259/500,\, 1039/2000] \times [1399/1000,\, 701/500]$ | 2446 |
| 116 | `mixp_57` | `mixed_perm` | 11 | 32 | $[259/500,\, 13/25] \times [701/500,\, 703/500]$ | 4521 |
| 117 | `mixp_58` | `mixed_perm` | 11 | 32 | $[2073/4000,\, 1039/2000] \times [279/200,\, 1399/1000]$ | 2165 |
| 118 | `mixp_59` | `mixed_perm` | 11 | 32 | $[1037/2000,\, 831/1600] \times [703/500,\, 141/100]$ | 3606 |
| 119 | `mixp_60` | `mixed_perm` | 11 | 32 | $[519/1000,\, 2079/4000] \times [141/100,\, 707/500]$ | 3809 |
| 120 | `mixp_61` | `mixed_perm` | 11 | 32 | $[831/1600,\, 2081/4000] \times [703/500,\, 141/100]$ | 2138 |
| 121 | `mixp_62` | `mixed_perm` | 11 | 32 | $[1039/2000,\, 8317/16000] \times [707/500,\, 177/125]$ | 2280 |
| 122 | `mixp_63` | `mixed_perm` | 11 | 32 | $[1039/2000,\, 8317/16000] \times [177/125,\, 709/500]$ | 2656 |
| 123 | `mixp_64` | `mixed_perm` | 11 | 32 | $[1039/2000,\, 261/500] \times [279/200,\, 701/500]$ | 2299 |
| 124 | `mixp_65` | `mixed_perm` | 11 | 32 | $[2079/4000,\, 1041/2000] \times [141/100,\, 707/500]$ | 2288 |
| 125 | `mixp_66` | `mixed_perm` | 11 | 32 | $[8317/16000,\, 4161/8000] \times [707/500,\, 709/500]$ | 2431 |
| 126 | `mixp_67` | `mixed_perm` | 11 | 32 | $[13/25,\, 1041/2000] \times [709/500,\, 5681/4000]$ | 2437 |
| 127 | `mixp_68` | `mixed_perm` | 11 | 32 | $[13/25,\, 261/500] \times [701/500,\, 703/500]$ | 2079 |
| 128 | `mixp_69` | `mixed_perm` | 11 | 32 | $[4161/8000,\, 2083/4000] \times [707/500,\, 709/500]$ | 2469 |
| 129 | `mixp_70` | `mixed_perm` | 11 | 32 | $[2081/4000,\, 1041/2000] \times [5681/4000,\, 569/400]$ | 2300 |
| 130 | `mixp_71` | `mixed_perm` | 11 | 32 | $[2081/4000,\, 1041/2000] \times [569/400,\, 1139/800]$ | 2990 |
| 131 | `mixp_72` | `mixed_perm` | 11 | 32 | $[2081/4000,\, 261/500] \times [703/500,\, 141/100]$ | 2240 |
| 132 | `mixp_73` | `mixed_perm` | 11 | 32 | $[1041/2000,\, 2083/4000] \times [57/40,\, 713/500]$ | 2453 |
| 133 | `mixp_74` | `mixed_perm` | 11 | 32 | $[1041/2000,\, 521/1000] \times [709/500,\, 569/400]$ | 2435 |
| 134 | `mixp_75` | `mixed_perm` | 11 | 32 | $[1041/2000,\, 261/500] \times [141/100,\, 707/500]$ | 2241 |
| 135 | `mixp_76` | `mixed_perm` | 11 | 32 | $[1041/2000,\, 261/500] \times [569/400,\, 57/40]$ | 4264 |
| 136 | `mixp_77` | `mixed_perm` | 11 | 32 | $[2083/4000,\, 521/1000] \times [57/40,\, 1427/1000]$ | 2806 |
| 137 | `mixp_78` | `mixed_perm` | 11 | 32 | $[2083/4000,\, 261/500] \times [707/500,\, 709/500]$ | 2182 |
| 138 | `mixp_79` | `mixed_perm` | 11 | 32 | $[521/1000,\, 1043/2000] \times [57/40,\, 893/625]$ | 4884 |
| 139 | `mixp_80` | `mixed_perm` | 11 | 32 | $[521/1000,\, 261/500] \times [709/500,\, 569/400]$ | 2218 |
| 140 | `mixp_81` | `mixed_perm` | 11 | 32 | $[1043/2000,\, 261/500] \times [57/40,\, 893/625]$ | 2431 |
| 141 | `mixp_82` | `mixed_perm` | 11 | 32 | $[1043/2000,\, 261/500] \times [893/625,\, 2861/2000]$ | 2592 |
| 142 | `mixp_83` | `mixed_perm` | 15 | 40 | $[517/1000,\, 5173/10000] \times [701/500,\, 1123/800]$ | 3783 |
| 143 | `mixp_84` | `mixed_perm` | 15 | 40 | $[517/1000,\, 259/500] \times [1399/1000,\, 701/500]$ | 4090 |
| 144 | `mixp_85` | `mixed_perm` | 15 | 40 | $[5173/10000,\, 259/500] \times [701/500,\, 2811/2000]$ | 5017 |
| 145 | `mixp_86` | `mixed_perm` | 15 | 40 | $[207/400,\, 259/500] \times [2811/2000,\, 563/400]$ | 6972 |
| 146 | `mixp_87` | `mixed_perm` | 15 | 40 | $[5177/10000,\, 2589/5000] \times [1409/1000,\, 881/625]$ | 3424 |
| 147 | `mixp_88` | `mixed_perm` | 15 | 40 | $[5177/10000,\, 2589/5000] \times [881/625,\, 7051/5000]$ | 3097 |
| 148 | `mixp_89` | `mixed_perm` | 15 | 40 | $[5177/10000,\, 10357/20000] \times [563/400,\, 5633/4000]$ | 4353 |
| 149 | `mixp_90` | `mixed_perm` | 15 | 40 | $[5177/10000,\, 10357/20000] \times [5633/4000,\, 1409/1000]$ | 5169 |
| 150 | `mixp_91` | `mixed_perm` | 15 | 40 | $[2589/5000,\, 10357/20000] \times [1409/1000,\, 881/625]$ | 4785 |
| 151 | `mixp_92` | `mixed_perm` | 15 | 40 | $[2589/5000,\, 10357/20000] \times [881/625,\, 7051/5000]$ | 3419 |
| 152 | `mixp_93` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 5179/10000] \times [1409/1000,\, 14093/10000]$ | 4201 |
| 153 | `mixp_94` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 5179/10000] \times [14093/10000,\, 881/625]$ | 5246 |
| 154 | `mixp_95` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 5179/10000] \times [881/625,\, 14099/10000]$ | 4984 |
| 155 | `mixp_96` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 5179/10000] \times [14099/10000,\, 7051/5000]$ | 3598 |
| 156 | `mixp_97` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 259/500] \times [563/400,\, 5633/4000]$ | 3970 |
| 157 | `mixp_98` | `mixed_perm` | 15 | 40 | $[10357/20000,\, 259/500] \times [5633/4000,\, 1409/1000]$ | 4800 |
| 158 | `mixp_99` | `mixed_perm` | 15 | 40 | $[259/500,\, 1037/2000] \times [703/500,\, 1409/1000]$ | 4338 |
| 159 | `mixp_100` | `mixed_perm` | 15 | 40 | $[2593/5000,\, 10373/20000] \times [28307/20000,\, 28311/20000]$ | 4591 |
| 160 | `mixp_101` | `mixed_perm` | 15 | 40 | $[2593/5000,\, 5187/10000] \times [283/200,\, 28307/20000]$ | 4909 |
| 161 | `mixp_102` | `mixed_perm` | 15 | 40 | $[2593/5000,\, 519/1000] \times [141/100,\, 707/500]$ | 4712 |
| 162 | `mixp_103` | `mixed_perm` | 15 | 40 | $[2593/5000,\, 519/1000] \times [707/500,\, 283/200]$ | 6009 |
| 163 | `mixp_104` | `mixed_perm` | 15 | 40 | $[10373/20000,\, 5187/10000] \times [28307/20000,\, 14157/10000]$ | 4188 |
| 164 | `mixp_105` | `mixed_perm` | 15 | 40 | $[10373/20000,\, 20753/40000] \times [14157/10000,\, 14159/10000]$ | 5176 |
| 165 | `mixp_106` | `mixed_perm` | 15 | 40 | $[5187/10000,\, 20751/40000] \times [14159/10000,\, 14163/10000]$ | 5476 |
| 166 | `mixp_107` | `mixed_perm` | 15 | 40 | $[5187/10000,\, 1297/2500] \times [283/200,\, 14157/10000]$ | 4040 |
| 167 | `mixp_108` | `mixed_perm` | 15 | 40 | $[20751/40000,\, 10377/20000] \times [14159/10000,\, 14163/10000]$ | 3863 |
| 168 | `mixp_109` | `mixed_perm` | 15 | 40 | $[1297/2500,\, 10377/20000] \times [14163/10000,\, 1417/1000]$ | 5421 |
| 169 | `mixp_110` | `mixed_perm` | 15 | 40 | $[1297/2500,\, 519/1000] \times [283/200,\, 14157/10000]$ | 3925 |
| 170 | `mixp_111` | `mixed_perm` | 15 | 40 | $[20753/40000,\, 519/1000] \times [14157/10000,\, 14159/10000]$ | 3554 |
| 171 | `mixp_112` | `mixed_perm` | 15 | 40 | $[10377/20000,\, 5189/10000] \times [14163/10000,\, 1417/1000]$ | 4152 |
| 172 | `mixp_113` | `mixed_perm` | 15 | 40 | $[10377/20000,\, 519/1000] \times [14159/10000,\, 14163/10000]$ | 3756 |
| 173 | `mixp_114` | `mixed_perm` | 15 | 40 | $[5189/10000,\, 519/1000] \times [14163/10000,\, 1417/1000]$ | 4268 |
| 174 | `mixp_115` | `mixed_perm` | 15 | 40 | $[519/1000,\, 1039/2000] \times [707/500,\, 177/125]$ | 4239 |
| 175 | `mixp_116` | `mixed_perm` | 15 | 40 | $[519/1000,\, 1039/2000] \times [177/125,\, 709/500]$ | 6622 |
| 176 | `mixp_117` | `mixed_perm` | 15 | 40 | $[649/1250,\, 1039/2000] \times [709/500,\, 7099/5000]$ | 6230 |
| 177 | `mixp_118` | `mixed_perm` | 15 | 40 | $[10387/20000,\, 1039/2000] \times [7099/5000,\, 2841/2000]$ | 3948 |
| 178 | `mixp_119` | `mixed_perm` | 15 | 40 | $[1039/2000,\, 13/25] \times [709/500,\, 2843/2000]$ | 5193 |
| 179 | `mixp_120` | `mixed_perm` | 15 | 40 | $[2079/4000,\, 13/25] \times [2843/2000,\, 569/400]$ | 3735 |
| 180 | `mixp_121` | `mixed_perm` | 15 | 40 | $[13/25,\, 2081/4000] \times [5681/4000,\, 7119/5000]$ | 4373 |
| 181 | `mixp_122` | `mixed_perm` | 15 | 40 | $[2081/4000,\, 1041/2000] \times [1139/800,\, 57/40]$ | 3728 |

### 6.6. Trusted computing base and verification summary

- **Default verifier parameters:** `verify.py` (3675 lines, 149981 bytes, SHA-256 `52a79e23b642203a99f897ca99be27562b95ec32c8fcfec344ccdfe0a5439c5b`) explicitly sets and checks `flint.ctx.threads = 1` and runs with Arb working precision `prec = 128` bits (default; minimum enforced `128`; `_tile_prec` keeps `base_prec` for all `sc_*` tiles with $\Lambda \le 23$ and all mixed tiles with $\Lambda \le 15$, covering every tile in `certificates.json`, and raises to at least `160` or `192` only for higher $\Lambda$). Volterra truncation order `_n_rad_for` uses `N_rad = 64` for $\Lambda \le 11$, `max(N_rad, 85)` for $\Lambda = 13$, `max(N_rad, 90)` for $\delta = 0$ and `max(N_rad, 95)` for mixed when $\Lambda = 15$, `max(N_rad, 110)` for $\Lambda = 17$, `max(N_rad, 125)` for $\Lambda = 19$, and `max(N_rad, 150)` for $\Lambda > 19$; in `verify_tile_pre`, `certify_iso_mixed` receives `n_rad_iso = _n_rad_for(L, False)` (so `64` at $\Lambda = 11$ and `95` at $\Lambda = 15$, used for both isolated $\varepsilon$ and isolated $\sigma$), while single-correlator isolated $\varepsilon$ uses `_n_rad_for(L, True)`. Continuum $\Delta$-degree `_deg_v_for` is `deg_v = 28` for $\Lambda \le 11$, `max(deg_v, 32)` for $13 \le \Lambda \le 15$, `max(deg_v, 36)` for $17 \le \Lambda \le 19$, and `max(deg_v, 42)` for $\Lambda > 19$; isolated $\varepsilon$ uses `24` (or `0` on a zero-width interval), and isolated $\sigma$ uses `0` if $h_s = 0$, `14` if $0 < h_s \le 1/200$, and `24` otherwise. For $\mathcal{S}_-$ `TM2` models, `build_om` uses `base_ds = 10` when $s_b - s_a \le 3/50$ (active on $[77/100, 83/100]$ for all spins), `12` when $3/50 < s_b - s_a \le 1/10$, and `deg_s = 16` otherwise (reduced by `_om_deg_s` whenever `base_ds >= 14`, so on $[11/50, 1]$ to `14` for $3 \le \ell \le 6$, `12` for $7 \le \ell \le 12$, and `10` for $\ell \ge 13$; `build_block_mixed_tm2` sets `ds = 0` when $s_a = s_b$); `taper_degs` shifts its radial-level thresholds upward by `0` ($\Lambda \le 11$), `14` ($13 \le \Lambda \le 15$), `22` ($17 \le \Lambda \le 19$), or `30` ($\Lambda > 19$). Isolated $\sigma$ uses `deg_s = 0` when $w_t = 0$, `8` when $0 < w_t \le 1/100$, `10` when $1/100 < w_t \le 1/10$, and `16` otherwise. In the full run, `verify.py` caches 892 shared $\delta = 0$ `TM1` block models (`cached_d0=892`), streams 501 shared $\mathcal{S}_-$ `TM2` block models via batched `arb_mat` contraction (`built_om=501`), and certifies all 181 tiles in `total_boxes=527149` branch-and-bound box evaluations, printing `ALL CHECKS PASSED`.
- **Trusted computing base (TCB):** (i) the analytic proofs in Sections 2–6 together with the two peer-reviewed Casimir PDE inputs [DO04] and [HOR13]; (ii) the standalone script `verify.py` (written independently of [PC4312] and [PC6652]; imports only `__future__`, `argparse`, `fractions`, `hashlib`, `json`, `pathlib`, `re`, `sys`, `time`, and `flint`; verified by AST inspection to contain zero `assert` statements, zero floating-point or complex literals, zero `float()` calls, and zero `not`-wrapped comparisons, and checked by runtime instrumentation on Stage 1, Stage 2, and representative tiles across all four modes for zero integer-by-integer `/`, zero float-producing `/`, `//`, or `**` operations, and zero Arb `==`/`!=` comparisons); (iii) the Python interpreter (tested on Python 3.13.18) and `python-flint` `0.9.0` (wrapping FLINT/Arb for exact `fmpz`/`fmpq`/`fmpq_mpoly_ctx` and outward-rounded `arb`/`arb_poly`/`arb_mat`); and (iv) the underlying operating system and CPU hardware. The C++17 double-double SOCP search solver and tile-paving script that produced the candidate integer vectors in `certificates.json` are **entirely outside** the TCB. There is no Lean or other proof-assistant formalization.
- **Clean-directory replays:** In separate clean directories containing only `cmp`-verified copies of `verify.py` and `certificates.json`, under `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 RAYON_NUM_THREADS=1` (plus an isolated empty `TMPDIR`, which remained empty) with Python `3.13.18` and `python-flint 0.9.0` (`flint.ctx.threads = 1`, explicitly set and checked in `verify.py`), both full 181-tile replays exited `0` with `0` bytes of stderr, created no extra files (no `__pycache__`), and produced byte-identical stdout (`187` lines, `19977` bytes, SHA-256 `265843aa5c737adeac0d03e773612da3f6140197f3c128d72cc8965c97e9d6d2`, saved verbatim as `check_output.txt`): `-I -B` took `2242.16 s` user + `37.21 s` sys (`2279.37 s` CPU; `50:07.41` wall at `75%` CPU on a shared host; `455720 KB` peak RSS), and `-I -OO -B` took `2181.34 s` user + `37.79 s` sys (`2219.13 s` CPU; `49:00.09` wall at `75%` CPU; `442528 KB` peak RSS). A separate full `-O` replay was not executed; bytecode comparison on Python `3.13.18` verified `compile(src, optimize=0) == compile(src, optimize=1)` and `compile(strip_doc, optimize=1) == compile(src, optimize=2)` (with zero `__doc__` or `__debug__` references in `verify.py`), and clean-directory single-tile `--only-tile eeee_01` checks passed (`315` boxes, `0` bytes stderr, no `__pycache__`) under `-I`, `-I -O -B`, `-O -B`, and `-OO -B` (plus `--symbolic-only` under `-I -B`). A 256-bit spot-check (`--prec 256 --only-tile eeee_01,ssss_34`) also exited `0` with `315` and `2284` boxes, matching the 128-bit counts.
- **Independent development cross-checks (outside the TCB):** (a) `_quad1_lb` (5,000 random interval balls plus 5 exact rational edge cases) and `_quad2_lin_lb` (3,000 random interval balls including 1,000 anisotropic valleys, plus non-finite inputs including `rv = 0`), `arb.lower()`/`arb.abs_upper()` exactness and enclosure (200 random plus 4 extreme-exponent/tiny-radius finite balls), and an exhaustive non-finite slot scan across all 3 inputs of `_quad1_lb` and all 7 inputs of `_quad2_lin_lb` (`inf`, `-inf`, `nan`, and `0 +/- inf`, with `0` or `1` in all remaining slots); (b) `_shift_oux_mats` exact rational containment (20 test points across 4 subboxes at `nu = 12, no = 24`), `certify_tail_scalar` hidden-dip controls (3/3: tiny dip near $(0.95, 0.98)$ rejected, quadratic $x$-boundary dip rejected, positive counterpart accepted), and $\Lambda = 7$ tail polynomial vs. direct $(4v)^\alpha (r/r_*)^E P_j(\eta)$ at 256 bits for 3 $(E, j)$ pairs (error $< 10^{-7}$ at $t = w = 1/100$); (c) $\Lambda = 15$ single-GFF $\sigma$-block enclosure at 256 bits (72 coefficients, max bound `1.59e-58`), $\Lambda = 23$ exact $\delta = 0, \tau = 1$ diagonal blocks ($\ell = 0, 2, 4, 10$, 256-bit, $O(t^{24}) < 10^{-25}$), and strict `arb` overlap between `contract_tm2_batch` and `contract_tm2_pair` at $\Lambda = 15$ (3 tiles $\times$ 3 points); (d) Python 3.10 AST parsing (`42075` nodes), `0` chained `==`/`!=`, and runtime instrumentation over Stage 1, Stage 2, and 9 representative tiles spanning all four modes and $\Lambda \in \{11, 15, 19, 23\}$ (`eeee_01`, `eeee_08`, `ssss_01`, `ssss_04`, `ssss_30`, `ssss_34`, `mixn_01`, `mixp_01`, `mixp_100`, plus the first $\mathcal{S}_-$ $\ell = 1$ box $[2, 5/2]$ for each of the three mixed tiles: `664611` `/`, `157306` `//`, `82077` `**`, `553177` `==`, `348` `!=`, `0` bad events); (e) 40 adversarial tamper tests under `-I -OO -B` (JSON float/`NaN`/`Infinity` tokens, duplicate and unexpected keys, wrong schema, booleans in `y` and `L`, trailing newlines in rational and integer strings, zero denominator, wrong gaps, duplicate tile IDs, `--prec 64`, zero/flipped/perturbed `y`, narrowed window, widened and shrunk `inner_box`, dropped tiles and $10^{-9}$ gaps including `ssss_32` and `mixp_83`, $s_1 = 1/2$, $\delta = 0$, $\delta^2 > 5/4$, extra `r_box`, lowered $X_0$, and `ssss_04`, `ssss_32`, and `mixp_83` shifted onto $(0.518148806, 1.41262528)$), all 40 exiting `1` with `VERIFICATION FAILED`; and (f) solver sanity checks confirming $(0.518148806, 1.41262528)$ remains allowed at $\Lambda = 15, X_0 = 40$ `mixed_perm` and $\Lambda = 23, X_0 = 56$ `sc_ssss`.

---

## 7. References

All published journal DOIs below were checked against Crossref metadata and `filter=updates:` on 2026-12-26 (10/10 returned zero updates, errata, or retractions). Only [DO04] and [HOR13] supply external mathematical premises (the quadratic and quartic conformal Casimir PDEs and eigenvalues in (C4)(3)). All unrefereed preprints, accepted Commons submissions, and the non-opened metadata-only item [Kai26] are cited strictly for attribution and comparison and are never used as premises.

### Published peer-reviewed articles (directly opened via latest arXiv version)

- **[DO04]** F. A. Dolan and H. Osborn, *Conformal partial waves and the operator product expansion*, Nuclear Physics B **678** (1–2), 491–507 (2004). DOI: `10.1016/j.nuclphysb.2003.11.016`. Opened: `arXiv:hep-th/0309180v2` (https://arxiv.org/abs/hep-th/0309180v2).
- **[PRER12]** Duccio Pappadopulo, Slava Rychkov, Johnny Espin, and Riccardo Rattazzi, *Operator product expansion convergence in conformal field theory* (arXiv title: *OPE Convergence in Conformal Field Theory*), Physical Review D **86** (10), 105043 (2012). DOI: `10.1103/PhysRevD.86.105043`. Opened: `arXiv:1208.6449v3` (https://arxiv.org/abs/1208.6449v3).
- **[HR13]** Matthijs Hogervorst and Slava Rychkov, *Radial coordinates for conformal blocks*, Physical Review D **87** (10), 106004 (2013). DOI: `10.1103/PhysRevD.87.106004`. Opened: `arXiv:1303.1111v2` (https://arxiv.org/abs/1303.1111v2).
- **[HOR13]** Matthijs Hogervorst, Hugh Osborn, and Slava Rychkov, *Diagonal limit for conformal blocks in d dimensions*, Journal of High Energy Physics **08** (2013) 014. DOI: `10.1007/JHEP08(2013)014`. Opened: `arXiv:1305.1321v3` (https://arxiv.org/abs/1305.1321v3).
- **[KPS14]** Filip Kos, David Poland, and David Simmons-Duffin, *Bootstrapping mixed correlators in the 3D Ising model*, Journal of High Energy Physics **11** (2014) 109. DOI: `10.1007/JHEP11(2014)109`. Opened: `arXiv:1406.4858v1` (https://arxiv.org/abs/1406.4858v1).
- **[RY16]** Slava Rychkov and Pierre Yvernay, *Remarks on the convergence properties of the conformal block expansion*, Physics Letters B **753**, 682–686 (2016). DOI: `10.1016/j.physletb.2016.01.004`. Opened: `arXiv:1510.08486v1` (https://arxiv.org/abs/1510.08486v1).
- **[KPSV16]** Filip Kos, David Poland, David Simmons-Duffin, and Alessandro Vichi, *Precision islands in the Ising and O(N) models*, Journal of High Energy Physics **08** (2016) 036. DOI: `10.1007/JHEP08(2016)036`. Opened: `arXiv:1603.04436v1` (https://arxiv.org/abs/1603.04436v1).
- **[GZ24]** Kausik Ghosh and Zechuan Zheng, *Numerical conformal bootstrap with analytic functionals and outer approximation*, Journal of High Energy Physics **09** (2024) 143. DOI: `10.1007/JHEP09(2024)143`. Opened: `arXiv:2307.11144v3` (https://arxiv.org/abs/2307.11144v3).
- **[CDE+25]** Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Alexandre Homrich, Petr Kravchuk, Aike Liu, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Bootstrapping the 3d Ising stress tensor*, Journal of High Energy Physics **03** (2025) 136. DOI: `10.1007/JHEP03(2025)136`. Opened: `arXiv:2411.15300v2` (https://arxiv.org/abs/2411.15300v2).

### Unrefereed preprints and companion archive (directly opened; non-premise)

- **[Ree26]** Marten Reehorst, *Region bounds, error margins and certified positivity in the numerical conformal bootstrap; Or the first mathematically rigorous bounds on the 3d Ising CFT critical exponents*, unrefereed preprint `arXiv:2610.20701v1` (14 October 2026), https://arxiv.org/abs/2610.20701v1; companion archive Zenodo v1 (16 October 2026), DOI: `10.5281/zenodo.21708207`, https://doi.org/10.5281/zenodo.21708207 (`README.md` inspected; certificate `.zip` archives not opened).
- **[CP26]** Li-Yuan Chiang and David Poland, *Conformal Bootstrap Unblocked*, unrefereed preprint `arXiv:2611.07004v1` (4 November 2026), https://arxiv.org/abs/2611.07004v1.
- **[Wan26]** Hanyong Wang, *Radial certificates for scalar gaps and mixed crossing in three dimensions* (`RadialBootstrap.pdf`, in Zenodo record *Bounds for the cubic Ising critical coupling and radial bootstrap certificates in three dimensions*), unrefereed preprint, Zenodo (13 December 2026), DOI: `10.5281/zenodo.25156817`, https://doi.org/10.5281/zenodo.25156817 (pp. 1–4 and record metadata inspected; other archive files and companion code not opened).
- **[CDE+26]** Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Petr Kravchuk, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Spectra and Correlators in the 3d Ising CFT*, unrefereed preprint `arXiv:2612.29505v1` (17 December 2026), https://arxiv.org/abs/2612.29505v1.
- **[Shm26a]** Yitzchak Shmalo, *Exact Crossing Certificates for a Light Scalar in Three Dimensions*, unrefereed preprint, Zenodo (21 December 2026; PDF dated December 2026), DOI: `10.5281/zenodo.25496546`, https://doi.org/10.5281/zenodo.25496546.
- **[Shm26b]** Yitzchak Shmalo, *Computer-assisted exclusion of a light scalar in a three-dimensional crossing problem*, unrefereed preprint, Zenodo (23 December 2026; PDF dated December 2026), DOI: `10.5281/zenodo.25572019`, https://doi.org/10.5281/zenodo.25572019.
- **[Shm26c]** Yitzchak Shmalo, *Conditional lower bounds for the anomalous dimension of the three-dimensional Ising model*, unrefereed preprint, Zenodo (24 December 2026; PDF dated December 2026), DOI: `10.5281/zenodo.25604724`, https://doi.org/10.5281/zenodo.25604724.
- **[Xu26]** Shuyang Xu, *Single-Correlator Bounds on the Lowest Even Scalar with Applications to the Three-Dimensional Ising Model*, unrefereed preprint, Zenodo (23 December 2026), DOI: `10.5281/zenodo.25558825`, https://doi.org/10.5281/zenodo.25558825.

### Prior accepted Physics Commons submissions (proof texts inspected; non-premise)

- **[PC4312]** Xiao Huang, *Exact Q(sqrt(2)) Certified Two-Sided Bounds on lambda_{sigma sigma epsilon} and Monte Carlo Audit for PC-10886*, Physics Commons accepted submission `#4312` (PC-10886, block N6, 22 December 2026), https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/tree/5da13683f99632b9cb051e06a761bdc562a4d6ac (proof text inspected; companion code not opened).
- **[PC6652]** Bo Chen, *Certified Wider-Window and Tighter Single-Correlator Conformal-Bootstrap Enclosure for the Three-Dimensional Ising Critical Exponents (PC-10886, Track 2 Block N2)*, Physics Commons accepted submission `#6652` (PC-10886, block N2, 24 December 2026), https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/tree/05927cfa4ac309f3e62061de8c3c47c4a863c18a (proof text inspected; companion code not opened).

### Published article located by metadata only (full text not opened; non-premise)

- **[Kai26]** Seer Kai, *Certified three-dimensional Ising critical exponents from harmonized bootstrap series and interval Monte Carlo*, The European Physical Journal B **99** (1), 8 (20 January 2026). DOI: `10.1140/epjb/s10051-025-01109-8`, https://doi.org/10.1140/epjb/s10051-025-01109-8. (Full text not opened; metadata and zero updates checked via Crossref.)
