# Conditional Certified Signed Two-Sided Bounds on $\lambda_{\varepsilon\varepsilon\varepsilon}$ and Tighter Bounds on $\lambda_{\sigma\sigma\varepsilon}$ in the 3D Ising CFT (PC-10886, Block N6)

**Problem:** PC-10886 (*Exact leading operator data of the three-dimensional Ising conformal theory*), 3D Ising collection, block N6 (*Certified OPE coefficients*).
**Claim:** `partial result`.

## 1. Scope, Main Results, and Prior-Art Comparison

### 1.1. Summary and scope

This document establishes **conditional, continuous-region, computer-assisted certified** two-sided bounds on the leading scalar OPE coefficients $\lambda_{\sigma\sigma\varepsilon}$ and $\lambda_{\varepsilon\varepsilon\varepsilon}$, and on their ratio $r := \lambda_{\varepsilon\varepsilon\varepsilon} / \lambda_{\sigma\sigma\varepsilon}$, in any unitary, parity- and $\mathbb{Z}_2$-invariant three-dimensional Euclidean conformal field theory satisfying the standard CFT axiom set $(A_0)$ and the explicit spectral hypotheses of §2.1, with the sign of $\varepsilon$ fixed by $\lambda_{\sigma\sigma\varepsilon} > 0$ (matching PC-10886). In particular, we obtain the **first certified signed (strictly positive) two-sided bounds on $\lambda_{\varepsilon\varepsilon\varepsilon}$** (the open `Next` rung of block N6) together with substantially tighter certified two-sided bounds on $\lambda_{\sigma\sigma\varepsilon}$ than accepted submission #4312 [13].

This is strictly a **partial result** for PC-10886: it does not determine $(\Delta_\sigma, \Delta_\varepsilon, \lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon})$ as exact closed-form constants or as the unique solution of a finite or integrable analytic system, and it does not prove that the critical 3D lattice Ising model converges to a continuum CFT obeying $(A_0)$, $(H_0)$, or $(H_1)$. Every theorem below is stated with its exact domain and spectral hypotheses:
- **Proposition 1** (single-correlator $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$, $(A_0) + (H_\varepsilon)$, no spin-$2$ gap) certifies $\lambda_{\varepsilon\varepsilon\varepsilon}^2 < 400$ for $\Delta_\varepsilon \in [123/100, 3/2]$ and $\lambda_{\varepsilon\varepsilon\varepsilon}^2 < 625$ for $\Delta_\varepsilon \in [3/2, 31/20]$.
- **Theorem 2** (conditional on $(\Delta_\sigma, \Delta_\varepsilon)$ lying in $R_{\mathrm{Reeh}} := [1011/2000, 27/50] \times [123/100, 31/20] = [0.5055, 0.54] \times [1.23, 1.55]$ or $R_{6652} := [1019/2000, 263/500] \times [63/50, 37/25] = [0.5095, 0.526] \times [1.26, 1.48]$, under $(A_0) + (H_0)$) uses **no** spin-$2$ gap, **no** stress tensor, and **no** Ward identity. It does not assume $\lambda_{\sigma\sigma\varepsilon} \neq 0$ a priori.
- **Theorem 3** (conditional on $(A_0) + (H_1)$, which includes the spin-$2$ gap $\Delta \in \{3\} \cup [11/2, \infty)$ in $\sigma \times \sigma$, and the initial window $\Delta_\sigma \in [1001/2000, 11/10] = [0.5005, 1.1]$) independently re-certifies the 61 integer localization functionals of accepted submission #6652 [14, Theorem 1(i)–(ii)] inside our own `verify.py` (Proposition 2) to place $(\Delta_\sigma, \Delta_\varepsilon)$ in the interior $R_{6652}^\circ = (1019/2000, 263/500) \times (63/50, 37/25)$, and then applies Theorem 2(b). Thus **no unrefereed preprint** (in particular, not [10, Theorem 2(ii)]) is used as a proof premise.
- **Theorem 4** (conditional on $(A_0) + (H_0)$ and the **independently assumed** benchmark box $R_{\mathrm{bench}} := [259/500, 5183/10000] \times [353/250, 14133/10000] = [0.5180, 0.5183] \times [1.4120, 1.4133]$, matching [13, Corollary 1]) drops the spin-$2$ gap and achieves $\lambda_{\sigma\sigma\varepsilon}^2 \in (221/200, 277/250) = (1.105, 1.108)$ and $r \in (71/50, 37/25) = (1.42, 1.48)$.

All four bootstrap truncation loopholes are closed for the mixed $(\sigma, \varepsilon)$ system: (i) continuous $(\Delta_\sigma, \Delta_\varepsilon)$ rectangles (not discrete point samples); (ii) all spins $\ell \in \mathbb{Z}_{\ge 0}$ and all twists $\tau \ge 1$ (including $\ell \to \infty$, $\tau \to \infty$, and both parities $(-1)^\ell = \pm 1$ in the $\mathbb{Z}_2$-odd sector) via a single compactified chart $[0, 1]^2$, plus analytic decoupling at the unitarity-bound poles $(\Delta, \ell) = (1/2, 0)$ and $\tau = 1, \ell \ge 1$; (iii) true untruncated conformal blocks via the exact 3D unequal-external diagonal Volterra recurrence and purely analytic uniform bounds $(n+1)^3$ and $(n+1)^4$ (Theorem 1, zero external Bernstein certificates); and (iv) rigorous `flint.arb` ball arithmetic plus exact `fractions.Fraction` algebraic and stratified-coverage verification in the single offline script `verify.py` (with zero floating-point literals, zero `float()` calls, and zero `assert` statements).

### 1.2. Main certified bounds

All decimal intervals for $\lambda_{\sigma\sigma\varepsilon}$ and $\lambda_{\varepsilon\varepsilon\varepsilon}$ are rounded outward to 12 decimal places and verified by exact rational squaring ($d_-^2 \le Q_-$, $d_+^2 \ge Q_+$) against the certified open rational intervals for $\lambda_{\sigma\sigma\varepsilon}^2$ and $\lambda_{\varepsilon\varepsilon\varepsilon}^2$.

| Result | Hypotheses & domain | $\lambda_{\sigma\sigma\varepsilon}^2$ (exact) | $\lambda_{\sigma\sigma\varepsilon}$ (outward) | $r = \lambda_{\varepsilon\varepsilon\varepsilon}/\lambda_{\sigma\sigma\varepsilon}$ (exact) | $\lambda_{\varepsilon\varepsilon\varepsilon}^2$ (exact) | $\lambda_{\varepsilon\varepsilon\varepsilon}$ (outward) |
| --- | --- | --- | --- | --- | --- | --- |
| **Prop. 1** | $(A_0), (H_\varepsilon)$; $\Delta_\varepsilon \in [123/100, 3/2]$ (resp. $[3/2, 31/20]$) | — | — | — | $< 400$ (resp. $< 625$) | $\lvert\lambda_{\varepsilon\varepsilon\varepsilon}\rvert < 20$ (resp. $< 25$) |
| **Thm. 2(a)** | $(A_0), (H_0)$; $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{Reeh}}$ (no spin-$2$ gap) | $(26/25, 57/50) = (1.04, 1.14)$ | $(1.019803902718, 1.067707825204)$ | $(13/10, 33/20) = (1.3, 1.65)$ | $(2197/1250, 123057/40000)$ | $(1.325745073534, 1.753974059102)$ |
| **Thm. 2(b)** | $(A_0), (H_0)$; $(\Delta_\sigma, \Delta_\varepsilon) \in R_{6652}$ (no spin-$2$ gap) | $(107/100, 57/50) = (1.07, 1.14)$ | $(1.034408043278, 1.067707825204)$ | $(27/20, 8/5) = (1.35, 1.6)$ | $(78003/40000, 1824/625)$ | $(1.396450858426, 1.708332520326)$ |
| **Thm. 3** | $(A_0), (H_1)$ ($\Delta_{T'} \ge 11/2$); $\Delta_\sigma \in [1001/2000, 11/10]$ | $(107/100, 57/50) = (1.07, 1.14)$ | $(1.034408043278, 1.067707825204)$ | $(27/20, 8/5) = (1.35, 1.6)$ | $(78003/40000, 1824/625)$ | $(1.396450858426, 1.708332520326)$ |
| **Thm. 4** | $(A_0), (H_0)$; $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{bench}}$ (assumed; no spin-$2$ gap) | $(221/200, 277/250) = (1.105, 1.108)$ | $(1.051189802081, 1.052615789356)$ | $(71/50, 37/25) = (1.42, 1.48)$ | $(1114061/500000, 379213/156250)$ | $(1.492689518955, 1.557871368246)$ |

Verified width-reduction factors (bracketed in Stage 4 of `verify.py`):
- On $R_{\mathrm{Reeh}}$ (no spin-$2$ gap), Theorem 2(a) (under $(H_0)$, which also uses the mixed-system uniqueness of $\sigma$ and $\varepsilon$ and $\Delta_{\sigma'} \ge 3$) vs. #4312 [13, Theorem 2] (single-correlator, $\lambda_{\sigma\sigma\varepsilon}^2 \in (43/50, 79/50)$): $7.20\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}^2$ and $6.88\text{–}6.89\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}$.
- Under $(H_1)$ ($\Delta_{T'} \ge 11/2$), Theorem 3 (on the wider window $\Delta_\sigma \in [0.5005, 1.1]$) vs. #4312 [13, Theorem 3] ($\Delta_\sigma \in [0.505, 0.5405]$, $\lambda_{\sigma\sigma\varepsilon}^2 \in (43/50, 36/25)$): $8.28\text{–}8.29\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}^2$ and $8.18\text{–}8.19\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}$.
- On $R_{\mathrm{bench}}$, Theorem 4 (no spin-$2$ gap, $\Delta_{\varepsilon'} \ge 3$) vs. #4312 [13, Corollary 1] (with $\Delta_{T'} \ge 11/2$, $\lambda_{\sigma\sigma\varepsilon}^2 \in (49/50, 113/100)$): $50.00\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}^2$ and $51.23\text{–}51.24\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}$; and vs. Chiang–Poland [11, §4.3, Table 1] (fixed point $(0.518149, 1.412625)$, stronger gap $\Delta_{\varepsilon'} \ge 3.8$, $\Lambda = 11$, finite-precision SDP, $[1.09451, 1.11457]$): $6.68\text{–}6.69\times$ narrower in $\lambda_{\sigma\sigma\varepsilon}^2$ (and well below the fixed-point single-functional upper bound $C_{\phi\phi\varepsilon}^2 < 1.32129$ of Ghosh–Zheng [8, §3.5.2, eq. (3.25)], which assumes only that the first nontrivial scalar has $\Delta > 0.7$).

### 1.3. Comparison with prior results

| Source | Status & rigor | Domain & extra gap assumptions | $\lambda_{\sigma\sigma\varepsilon}$ or $\lambda_{\sigma\sigma\varepsilon}^2$ | $\lambda_{\varepsilon\varepsilon\varepsilon}$ (or $r$) |
| --- | --- | --- | --- | --- |
| Kos et al. (2016) [7, §3, eqs. (3.1)–(3.5)] | Published; numerical SDP (discrete points, truncated blocks/spins) | Mixed $(\sigma, \varepsilon)$, $\Lambda = 43$ ($r$), $\Lambda = 27$ (magnitudes); $\Delta_{\sigma'}, \Delta_{\varepsilon'} \ge 3$ | $\lambda_{\sigma\sigma\varepsilon} = 1.0518537(41)$ | $\lambda_{\varepsilon\varepsilon\varepsilon} = 1.532435(19)$; $r = 1.456889(50)$ |
| Ghosh–Zheng (2024) [8, §3.5.2, eq. (3.25)] | Published; single product analytic functional (numerical evaluation, not interval-certified) | Fixed $(0.518149, 1.412625)$; first nontrivial scalar $\Delta > 0.7$ | $C_{\phi\phi\varepsilon}^2 < 1.32129$ (upper only) | None |
| Chang et al. (2025) [9, Table 1, §5.2, Fig. 7, Table 6] | Published; numerical SDP (non-bold OPE errors from $\mathbb{R}^7$ cloud of 41 allowed $\Lambda = 43$ points) | Mixed $(T, \sigma, \varepsilon)$; $\Delta_{T'} \ge 4$, $\tau \ge 1 + 10^{-6}$, scalar gaps $\ge 3$ | $\lambda_{\sigma\sigma\varepsilon} = 1.05185373(11)$ | $\lambda_{\varepsilon\varepsilon\varepsilon} = 1.53244304(58)$ |
| Reehorst (2026) [10, §8 Thm. 2(ii), §10 Lemmas 11–12] | Unrefereed preprint (14 Oct 2026); certified $\Lambda = 9$ (not used as premise) | $\Delta_\sigma \in [0.505, 0.5405]$, $\Delta_{T'} \ge 11/2 \Rightarrow R_{\mathrm{Reeh}}^\circ$; mixed tail $\tfrac{1}{4} \cdot 3^m$ only | None | None |
| Chiang–Poland (2026) [11, §4.3 Table 1, App. B] | Unrefereed preprint (4 Nov 2026); Gram SDP, no block/spin truncation, finite-precision 256-bit `SDPJSolver.jl` ($10^{-24}$ thresholds) | Fixed $(0.518149, 1.412625)$; $\Delta_{\varepsilon'} \ge 3.8$; $\Lambda = 5, 7, 9, 11$ | $\lambda_{\sigma\sigma\varepsilon}^2 \in [1.09451, 1.11457]$ ($\Lambda = 11$) | None |
| Chang et al. (2026) [12, Table 1] | Unrefereed preprint (17 Dec 2026); non-rigorous numerical SDP | Mixed $(T, \sigma, \varepsilon)$, $\Lambda = 51$, aggressive gaps (Table 3 of [12]) | $\lambda_{\sigma\sigma\varepsilon} = 1.051853740(14)$ | $\lambda_{\varepsilon\varepsilon\varepsilon} = 1.532443035(74)$ |
| Huang, #4312 (2026) [13, Thms. 2–3, Cor. 1] | Accepted Commons (Grade B); exact $\mathbb{Q}(\sqrt{2})$ Bernstein + `arb` for $(4r_*)^{\Delta_\varepsilon}$ and outward $\sqrt{\cdot}$, $\Lambda = 5$ (Thm. 3 uses [10, Thm. 2(ii)]) | $R_{\mathrm{Reeh}}$ ($T=0$); $[0.505, 0.5405]$ ($T=1$); $R_{\mathrm{bench}}$ ($T=1$) | $\lambda_{\sigma\sigma\varepsilon}^2 \in (43/50, 79/50)$; $(43/50, 36/25)$; $(49/50, 113/100)$ | None |
| Chen, #6652 (2026) [14, Thm. 1(i)–(ii)] | Accepted Commons (Grade B); exact $\mathbb{Z}[\sqrt{2}]$ Bernstein, 61 tiles ($\Lambda = 9, 11$) | $\Delta_\sigma \in [0.5005, 1.1]$, $\Delta_{T'} \ge 11/2 \Rightarrow R_{6652}^\circ$ | $\lambda_{\sigma\sigma\varepsilon} \neq 0$ (no quantitative bound) | None |
| **This work** (Thms. 2–4) | Rigorous `flint.arb` + exact `Fraction`; self-contained (zero unrefereed premises) | $R_{\mathrm{Reeh}}$ ($(H_0)$); $R_{6652}$ ($(H_0)$) / $[0.5005, 1.1]$ ($(H_1)$); $R_{\mathrm{bench}}$ ($(H_0)$) | $\lambda_{\sigma\sigma\varepsilon}^2 \in (1.04, 1.14)$; $(1.07, 1.14)$; $(1.105, 1.108)$ | $\lambda_{\varepsilon\varepsilon\varepsilon} \in (1.325745073534, 1.753974059102)$; $(1.396450858426, 1.708332520326)$; $(1.492689518955, 1.557871368246)$ |

### 1.4. Per-result novelty classification

Every theorem, proposition, and lemma in this document is listed separately below with its closest prior references (note that Theorem 1 generalizes the $\delta = 0$ Rychkov–Yvernay formula [6, eqs. (3.6)–(3.10)] and the $\delta = 0$ bounds of [13, Theorem 1] and [14, §3.2] to unequal externals $\delta \neq 0$, and replaces the geometric $\tfrac{1}{4} \cdot 3^m$ bound of [10, §10, Lemmas 11–12, pp. 73–75] with an analytic polynomial bound).

| Result | Classification | Closest prior work and exact locators |
| --- | --- | --- |
| Lemma 1 (termwise differentiation on polydisc) | `restatement of known/textbook result` | [2, §§2, 5.2, eq. (5.9)]; [3, §§2–3, eqs. (2.15), (3.2)–(3.3)]; [5, §§3.1–3.2, eqs. (3.5), (3.10)] |
| Lemma 2 (unitarity-bound decoupling, $\ell = 0$ and $\ell \ge 1$) | `restatement of known/textbook result` | Standard CFT null-state/Todorov argument; scalar case also in [10, App. F, Lemma 14, p. 91] (unrefereed, context only) |
| Theorem 1 (3D diagonal Volterra recurrence & uniform bounds) | `generalization/refinement` | [4, eqs. (2.13a), (2.16), (2.18)–(2.19)]; $\delta = 0$ case [6, eqs. (3.6)–(3.10)], [13, §3, Theorem 1], [14, §3.2]; $\delta \neq 0$ geometric bound [10, §10, Lemmas 11–12, pp. 73–75] (unrefereed, context only) |
| Lemma 3 (transverse Casimir $(a, b)$ recursion & weighted degree) | `restatement of known/textbook result` | [1, eqs. (2.3)–(2.4)]; [4, eqs. (2.3), (2.5), (2.7)]; [13, §2] |
| Lemma 4 (soundness of single-chart Taylor–Bernstein certifier) | `generalization/refinement` | [5, §3.2, eqs. (3.10)–(3.11)]; [7, §2.1, eqs. (2.4)–(2.5)]; [13, §4, Proposition]; [14, §5]; [10, §8] (unrefereed, context only) |
| Proposition 1 (certified $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ upper bound on $\lambda_{\varepsilon\varepsilon\varepsilon}^2$) | `new` | No prior certified continuous-interval bound on $\lambda_{\varepsilon\varepsilon\varepsilon}^2$; numerical values [7, eq. (3.5)], [9, Table 1], [12, Table 1] (unrefereed, context only) |
| Proposition 2 (re-certification of N2 localization to $R_{6652}^\circ$) | `independent re-derivation / rigorous certification of known result` | [14, §1, Theorem 1(i)–(ii)] (61 integer functionals reused as untrusted witnesses and re-certified); narrower window in [10, §8, Theorem 2(ii), eq. (8.3)] (unrefereed, context only) |
| Theorem 2 (certified $(H_0)$ bounds on $R_{\mathrm{Reeh}}$ and $R_{6652}$) | `new` | First certified signed $\lambda_{\varepsilon\varepsilon\varepsilon}$ and $r$ bounds; refines $\lambda_{\sigma\sigma\varepsilon}$ of [13, §5, Theorem 2]; numerical [7, eqs. (3.3)–(3.5)], [9, Table 1] |
| Theorem 3 (certified $(H_1)$ bounds for $\Delta_\sigma \in [1001/2000, 11/10]$) | `new` | First certified signed $\lambda_{\varepsilon\varepsilon\varepsilon}$ under N1/N2 hypotheses; refines $\lambda_{\sigma\sigma\varepsilon}$ and widens window vs. [13, §5, Theorem 3] using [14, §1, Theorem 1(i)–(ii)] |
| Theorem 4 (conditional $(H_0)$ bounds on $R_{\mathrm{bench}}$) | `new` | First certified signed $\lambda_{\varepsilon\varepsilon\varepsilon}$ on $R_{\mathrm{bench}}$; refines $\lambda_{\sigma\sigma\varepsilon}$ vs. [13, §5, Corollary 1], [8, §3.5.2, eq. (3.25)], and [11, §4.3, Table 1] (unrefereed, fixed point, $\Delta_{\varepsilon'} \ge 3.8$) |

---

## 2. Axioms, Normalizations, Crossing Equations, Convergence, and Decoupling

### 2.1. CFT axioms and spectral hypotheses

We work in three-dimensional Euclidean space $\mathbb{R}^3$ and separate the standard continuum CFT framework from the spectral hypotheses used in each result.

- **Axiom set $(A_0)$ (unitary, parity- and $\mathbb{Z}_2$-invariant 3D CFT):** Let $\mathcal{T}$ be a unitary (reflection-positive), parity- and $\mathbb{Z}_2$-invariant three-dimensional Euclidean conformal field theory with a unique identity operator $\mathbf{1}$ ($\Delta = 0$, $\ell = 0$), and an at most countable primary spectrum in the operator product expansions (OPEs) of the real (Hermitian), parity-even scalar primaries $\sigma$ ($\mathbb{Z}_2$-odd, scaling dimension $\Delta_\sigma > 1/2$) and, when present, $\varepsilon$ ($\mathbb{Z}_2$-even, scaling dimension $\Delta_\varepsilon \ge 1/2$). (If $\sigma$ were parity-odd and $\varepsilon$ parity-even, the same crossing equations would hold with the $\mathbb{Z}_2$-odd scalar uniqueness in $(H_0)$–$(H_1)$ placed in the parity-odd sector; in the 3D Ising universality class both are parity-even.) Every non-identity primary appearing in the OPE of two scalar primaries is a symmetric traceless tensor (STT) of integer spin $\ell \in \mathbb{Z}_{\ge 0}$ obeying the 3D unitarity bounds $\Delta \ge 1/2$ for $\ell = 0$ and $\Delta \ge \ell + 1$ (twist $\tau := \Delta - \ell \ge 1$) for $\ell \ge 1$. Primaries saturating a unitarity bound obey the standard null-state equations inside correlation functions at pairwise separated points: $\partial_x^2 \mathcal{O}(x) = 0$ for $(\Delta, \ell) = (1/2, 0)$ and $\partial_\mu J^{\mu \mu_2 \cdots \mu_\ell}(x) = 0$ for $(\Delta, \ell) = (\ell + 1, \ell)$ with $\ell \ge 1$. Four-point functions of $\sigma$ and $\varepsilon$ are permutation-symmetric at separated points and admit radial-quantization conformal block expansions converging for all Euclidean radial coordinates $|\rho| < 1$ with reflection-positive inner product [2, §§2, 5.2; 3, §§2–3].

- **Normalization (matching PC-10886 verbatim):** We normalize the real scalar primaries $\sigma$ and $\varepsilon$ by
  $$\langle \sigma(x)\sigma(y)\rangle = |x - y|^{-2\Delta_\sigma}, \qquad \langle \varepsilon(x)\varepsilon(y)\rangle = |x - y|^{-2\Delta_\varepsilon},$$
  and define the scalar three-point OPE coefficients $\lambda_{ABC} \in \mathbb{R}$ (for $A, B, C \in \{\sigma, \varepsilon\}$) by
  $$\langle A(x_1) B(x_2) C(x_3)\rangle = \lambda_{ABC}\, |x_1 - x_2|^{-(\Delta_A + \Delta_B - \Delta_C)} |x_2 - x_3|^{-(\Delta_B + \Delta_C - \Delta_A)} |x_3 - x_1|^{-(\Delta_C + \Delta_A - \Delta_B)}.$$
  By permutation symmetry of Euclidean scalar correlators at separated points, $\lambda_{\sigma\sigma\varepsilon} = \lambda_{\sigma\varepsilon\sigma} = \lambda_{\varepsilon\sigma\sigma}$. Once $\lambda_{\sigma\sigma\varepsilon} \neq 0$ is proved, we fix the sign of $\varepsilon$ (replacing $\varepsilon \mapsto -\varepsilon$ if needed) so that $\lambda_{\sigma\sigma\varepsilon} > 0$. Note that under $\varepsilon \mapsto -\varepsilon$ both $\lambda_{\sigma\sigma\varepsilon}$ and $\lambda_{\varepsilon\varepsilon\varepsilon}$ change sign, so the ratio $r := \lambda_{\varepsilon\varepsilon\varepsilon} / \lambda_{\sigma\sigma\varepsilon}$ is invariant under the sign choice, and $\lambda_{\varepsilon\varepsilon\varepsilon} = r \lambda_{\sigma\sigma\varepsilon}$ has the same sign as $r$ once $\lambda_{\sigma\sigma\varepsilon} > 0$.

- **Hypothesis $(H_\varepsilon)$ (single-correlator $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ relevance):** $\varepsilon$ is a real parity-even $\mathbb{Z}_2$-even scalar primary of dimension $\Delta_\varepsilon < 3$, and every other non-identity parity-even $\mathbb{Z}_2$-even scalar primary appearing in $\varepsilon \times \varepsilon$ has $\Delta \ge 3$ (in particular, $\lambda_{\varepsilon\varepsilon\varepsilon} = 0$ is permitted). No spin-$2$ gap, stress tensor, or $\mathbb{Z}_2$-odd assumption is imposed.

- **Hypothesis $(H_0)$ (mixed relevance and uniqueness, no spin-$2$ gap):** $\sigma$ is the unique (multiplicity-$1$) parity-even $\mathbb{Z}_2$-odd scalar primary with $\Delta < 3$, and $\varepsilon$ is the unique (multiplicity-$1$) non-identity parity-even $\mathbb{Z}_2$-even scalar primary with $\Delta < 3$. Thus every other non-identity scalar primary in $\sigma \times \sigma$ or $\varepsilon \times \varepsilon$ has $\Delta \ge 3$, and every other scalar primary in $\sigma \times \varepsilon$ has $\Delta \ge 3$ (marginal scalars at $\Delta = 3$ are permitted, and parity-odd scalars decouple from the OPE of two parity-even scalars by parity). No assumption is made on $\lambda_{\sigma\sigma\varepsilon} \neq 0$ a priori, on the existence or uniqueness of a stress tensor, on the stress-tensor Ward identity, or on any spin-$2$ gap above $\Delta = 3$.

- **Hypothesis $(H_1)$ (N1/N2 spectral assumptions with spin-$2$ gap):** $\sigma$ is the unique (multiplicity-$1$) parity-even $\mathbb{Z}_2$-odd scalar primary with $\Delta < 3$; there is *at most one* (multiplicity at most $1$) non-identity parity-even $\mathbb{Z}_2$-even scalar primary with $\Delta < 3$; and every $\mathbb{Z}_2$-even spin-$2$ primary appearing in $\sigma \times \sigma$ satisfies $\Delta \in \{3\} \cup [11/2, \infty)$. (Neither existence of a nonzero coupling $\lambda_{\sigma\sigma T}$, nor uniqueness of $T$ at $\Delta = 3$, nor the stress-tensor Ward identity is used; hence $(H_1)$ is implied by the standard N1/N2 assumptions of a single relevant $\mathbb{Z}_2$-odd scalar, at most one relevant $\mathbb{Z}_2$-even scalar, a conserved stress tensor at $\Delta = 3$, and $\Delta_{T'} \ge 11/2$.)

Remark on multiplicity $1$: if a single non-identity parity-even $\mathbb{Z}_2$-even scalar primary $\varepsilon$ of dimension $\Delta_\varepsilon < 3$ exists (multiplicity $1$), then $\varepsilon^\dagger$ is proportional to $\varepsilon$, so after fixing a constant phase $\varepsilon$ is Hermitian (real) with $\langle \varepsilon(x)\varepsilon(y)\rangle = |x - y|^{-2\Delta_\varepsilon}$ and real $\lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon}$. Multiplicity $1$ of $\sigma$ and $\varepsilon$ is essential for reducing the isolated $(\sigma, \varepsilon)$ contribution in the mixed crossing system to a single rank-$1$ quadratic $q(r)$ [7, eqs. (2.4)–(2.5)]. By contrast, all continuum primaries ($\Delta \ge 3$ for $\ell = 0$, or $\ell \ge 1$) may have arbitrary degeneracy and may even transform in complex representations of an additional global symmetry.

### 2.2. Four-point functions, block normalization, and the five crossing equations

For $\phi_1, \phi_2, \phi_3, \phi_4 \in \{\sigma, \varepsilon\}$, set $x_{ij} := |x_i - x_j|$, $\Delta_{ij} := \Delta_i - \Delta_j$, and
$$u = \frac{x_{12}^2 x_{34}^2}{x_{13}^2 x_{24}^2} = z\bar{z}, \qquad v = \frac{x_{14}^2 x_{23}^2}{x_{13}^2 x_{24}^2} = (1 - z)(1 - \bar{z}),$$
and define the stripped four-point function $G_{1234}(u, v)$ by [4, eq. (1.1); 5, §3.1]
$$\langle \phi_1(x_1)\phi_2(x_2)\phi_3(x_3)\phi_4(x_4)\rangle = \frac{1}{x_{12}^{\Delta_1 + \Delta_2} x_{34}^{\Delta_3 + \Delta_4}} \left(\frac{x_{24}}{x_{14}}\right)^{\Delta_{12}} \left(\frac{x_{14}}{x_{13}}\right)^{\Delta_{34}} G_{1234}(u, v).$$
We use the Hogervorst–Osborn–Rychkov (HOR) conformal-block normalization [4, eq. (1.7)],
$$g_{\Delta, \ell}^{\Delta_{12}, \Delta_{34}}(z, z) \sim z^{\Delta} \qquad (z \to 0^+),$$
with $g_{0, 0}^{0, 0}(z, \bar{z}) = 1$. To check the exact match with PC-10886 for an exchanged unit-normalized scalar primary $C$ ($\ell = 0$), place $x_1 = 0$, $x_2 = z e_1$ ($0 < z < 1$), $x_3 = e_1$, and send $|x_4| \to \infty$. Then $u \to z^2$, $v \to (1 - z)^2$, $x_{24}/x_{14} \to 1$, and $x_{34}^{-(\Delta_3+\Delta_4)}(x_{14}/x_{13})^{\Delta_3 - \Delta_4} \sim |x_4|^{-2\Delta_4}$, so $|x_4|^{2\Delta_4}\langle \phi_1(0)\phi_2(z e_1)\phi_3(e_1)\phi_4(x_4)\rangle \to z^{-(\Delta_1+\Delta_2)} G_{1234}(z^2, (1-z)^2)$. From the PC-10886 two- and three-point functions, the leading OPE term of $C$ in $\phi_1(0)\phi_2(z e_1)$ is $\lambda_{12C} z^{\Delta_C - \Delta_1 - \Delta_2} C(0)$, and $\lim_{|x_4|\to\infty} |x_4|^{2\Delta_4}\langle C(0)\phi_3(e_1)\phi_4(x_4)\rangle = \lambda_{C34} = \lambda_{34C}$. Hence $C$ contributes $\lambda_{12C}\lambda_{34C}\, g_{\Delta_C, 0}^{\Delta_{12}, \Delta_{34}}(z, \bar{z})$ with unit prefactor. (As a sanity check, for the 3D free massless real scalar $\phi$ with $\Delta_\phi = 1/2$ and $\varepsilon = {:}\phi^2{:}/\sqrt{2}$, $\lambda_{\phi\phi\varepsilon} = \sqrt{2}$, so $p_{1,0} = \lambda_{\phi\phi\varepsilon}^2 = 2$; and in a single generalized free field, $\lambda_{\varepsilon\varepsilon\varepsilon} = 2\sqrt{2}$, so $r = 2$.)

Set $\delta := \Delta_\sigma - \Delta_\varepsilon$ and $\bar{\Delta} := (\Delta_\sigma + \Delta_\varepsilon)/2$, and introduce the radial coordinate [3, 4, 5]
$$\rho(z) = \frac{z}{(1 + \sqrt{1 - z})^2}, \qquad z(\rho) = \frac{4\rho}{(1 + \rho)^2}, \qquad 1 - z(\rho) = \left(\frac{1 - \rho}{1 + \rho}\right)^2,$$
with crossing-symmetric value $r_* := \rho(1/2) = 3 - 2\sqrt{2} \in (0.171, 0.172)$. Note that $g_{\Delta, \ell}^{\Delta_{12}, \Delta_{34}}(z, z) \sim (4\rho)^\Delta$ as $\rho \to 0^+$.

To relate the $\mathbb{Z}_2$-odd channels $(\varepsilon\sigma\sigma\varepsilon)$ and $(\sigma\varepsilon\sigma\varepsilon)$ and fix all signs directly from reflection positivity, place $x_1 = \rho$, $x_2 = -\rho$, $x_3 = -1$, $x_4 = 1$ in a two-plane $\mathbb{C} \subset \mathbb{R}^3$ with $\rho = r e^{i\theta}$, $0 < r < 1$. Then $x_{12} = 2r$, $x_{34} = 2$, $x_{14} = x_{23} = |1 - \rho|$, $x_{13} = x_{24} = |1 + \rho|$, $u = z(\rho)z(\bar{\rho})$, and $v = (1 - z(\rho))(1 - z(\bar{\rho})) = |1 - \rho|^4 / |1 + \rho|^4$. For $(\varepsilon, \sigma, \sigma, \varepsilon)$ we have $\Delta_{12} = -\delta$, $\Delta_{34} = \delta$, so $(x_{24}/x_{14})^{-\delta}(x_{14}/x_{13})^{\delta} = v^{\delta/2}$ and
$$v^{\delta/2} G_{\varepsilon\sigma\sigma\varepsilon}(u, v) = 4^{\Delta_\sigma + \Delta_\varepsilon} r^{\Delta_\sigma + \Delta_\varepsilon} \langle \varepsilon(\rho)\sigma(-\rho)\sigma(-1)\varepsilon(1)\rangle.$$
In radial quantization, let $|\psi\rangle = \varepsilon(1)\sigma(-1)|0\rangle$ (invariant under $SO(2)$ rotations fixing the real axis); inversion fixes $\pm 1$, so $\langle \psi| = \langle 0|\sigma(-1)\varepsilon(1)$ and the right-hand side is $4^{\Delta_\sigma+\Delta_\varepsilon}\langle \psi| r^{D} R(\theta) |\psi\rangle$. Restricting to the conformal multiplet of a $\mathbb{Z}_2$-odd primary $\mathcal{O}$ of dimension $\Delta$ and spin $\ell$ and decomposing into $SO(3)$ spin-$j$ eigenstates at level $n$ ($E = \Delta + n$, with $j \in \{\ell + n, \ell + n - 2, \dots, \max(\ell - n, (\ell + n) \bmod 2)\}$ [3, eq. (2.15)]), reflection positivity and the normalization $P_j(1) = 1$ of the 3D Legendre polynomials yield
$$v^{\delta/2} g_{\Delta, \ell}^{-\delta, \delta}(z, \bar{z}) = \sum_{n=0}^{\infty} \sum_{j} B_{n, j}\, r^{\Delta + n} P_j(\cos\theta), \qquad B_{n, j} \ge 0, \quad B_{0, \ell} = 4^\Delta,$$
and
$$G_{\varepsilon\sigma\sigma\varepsilon}(u, v) = \sum_{\mathcal{O}_-} p_{\mathcal{O}_-}\, g_{\Delta, \ell}^{-\delta, \delta}(z, \bar{z}), \qquad p_{\mathcal{O}_-} \ge 0,$$
with $p_\sigma = \lambda_{\varepsilon\sigma\sigma}\lambda_{\sigma\varepsilon\sigma} = \lambda_{\sigma\sigma\varepsilon}^2$. Exchanging $x_1 \leftrightarrow x_2$ sends $\rho \mapsto -\rho$ (i.e., $\theta \mapsto \theta + \pi$, $(u, v) \mapsto (u/v, 1/v)$), while for $(\sigma, \varepsilon, \sigma, \varepsilon)$ the kinematic factor $(x_{24}/x_{14})^\delta (x_{14}/x_{13})^\delta = (x_{24}/x_{13})^\delta = 1$ at $(\rho, -\rho, -1, 1)$. Thus $G_{\sigma\varepsilon\sigma\varepsilon}(u, v) = v^{-\delta/2} G_{\varepsilon\sigma\sigma\varepsilon}(u/v, 1/v)$. Because $P_j(-\cos\theta) = (-1)^j P_j(\cos\theta) = (-1)^{\ell + n} P_j(\cos\theta)$ for every $j \equiv \ell + n \pmod 2$, the HOR-normalized block ($g_{\Delta, \ell}^{\delta, \delta}(z, z) \sim +(4r)^\Delta$) satisfies
$$g_{\Delta, \ell}^{\delta, \delta}(z, \bar{z}) = \sum_{n=0}^{\infty} \sum_{j} (-1)^n B_{n, j}\, r^{\Delta + n} P_j(\cos\theta), \qquad G_{\sigma\varepsilon\sigma\varepsilon}(u, v) = \sum_{\mathcal{O}_-} (-1)^\ell p_{\mathcal{O}_-}\, g_{\Delta, \ell}^{\delta, \delta}(z, \bar{z}).$$
(This agrees with Kos–Poland–Simmons-Duffin [5, eqs. (3.10), (4.4), (4.6), fn. 17]: their blocks satisfy $g^{\mathrm{KPS}}_{\Delta, \ell} = (-1)^\ell 4^{-\Delta} g_{\Delta, \ell}$ since $C_\ell^\nu(1) = (2\nu)_\ell / \ell!$, so switching to $g_{\Delta, \ell}$ moves $(-1)^\ell$ from the $\varepsilon\sigma,\sigma\varepsilon$ terms to the $\sigma\varepsilon,\sigma\varepsilon$ term and sets $p_{\mathcal{O}_-} = 4^{-\Delta}(\lambda^{\mathrm{KPS}}_{\sigma\varepsilon\mathcal{O}_-})^2 \ge 0$.) Setting $\delta = 0$ also shows immediately that $B_{n, j} = 0$ for all odd $n$ in $g_{\Delta, \ell}^{0, 0}$ [3, §3, fns. 13–14].

For the $\mathbb{Z}_2$-even channels, Bose symmetry of $\sigma \times \sigma$ and $\varepsilon \times \varepsilon$ restricts $\mathcal{O}_+$ to even spins $\ell \in 2\mathbb{Z}_{\ge 0}$. Applying radial quantization to real linear combinations $c_1 4^{\Delta_\sigma}\sigma(1)\sigma(-1)|0\rangle + c_2 4^{\Delta_\varepsilon}\varepsilon(1)\varepsilon(-1)|0\rangle$ (and taking the real part, since $G_{\sigma\sigma\varepsilon\varepsilon} = G_{\varepsilon\varepsilon\sigma\sigma}$ is real on the Euclidean slice) shows that each $\mathbb{Z}_2$-even primary (or degenerate $(\Delta, \ell)$ eigenspace, summing over an orthonormal basis of primaries) contributes a real symmetric positive semidefinite $2 \times 2$ matrix
$$P_{\mathcal{O}_+} = \begin{pmatrix} p_{\mathcal{O}_+}^{ss} & p_{\mathcal{O}_+}^{se} \\ p_{\mathcal{O}_+}^{se} & p_{\mathcal{O}_+}^{ee} \end{pmatrix} \succeq 0$$
(in a real primary basis, $p^{ss} = \tilde{\lambda}_{\sigma\sigma\mathcal{O}}^2$, $p^{se} = \tilde{\lambda}_{\sigma\sigma\mathcal{O}}\tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}$, $p^{ee} = \tilde{\lambda}_{\varepsilon\varepsilon\mathcal{O}}^2$; for $\mathbf{1}$, $p^{ss} = p^{se} = p^{ee} = 1$; for $\varepsilon$, $p^{ss} = \lambda_{\sigma\sigma\varepsilon}^2$, $p^{se} = \lambda_{\sigma\sigma\varepsilon}\lambda_{\varepsilon\varepsilon\varepsilon}$, $p^{ee} = \lambda_{\varepsilon\varepsilon\varepsilon}^2$) to $G_{\sigma\sigma\sigma\sigma}$, $G_{\sigma\sigma\varepsilon\varepsilon}$, and $G_{\varepsilon\varepsilon\varepsilon\varepsilon}$ multiplying $g_{\Delta, \ell}^{0, 0}(z, \bar{z})$.

Imposing $x_1 \leftrightarrow x_3$ symmetry on $\langle\sigma\sigma\sigma\sigma\rangle$, $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$, $\langle\sigma\varepsilon\sigma\varepsilon\rangle$, and $\langle\sigma\sigma\varepsilon\varepsilon\rangle$ gives [5, eqs. (3.5), (3.10)]
$$v^{\Delta_\sigma} G_{\sigma\sigma\sigma\sigma}(u, v) = u^{\Delta_\sigma} G_{\sigma\sigma\sigma\sigma}(v, u), \qquad v^{\Delta_\varepsilon} G_{\varepsilon\varepsilon\varepsilon\varepsilon}(u, v) = u^{\Delta_\varepsilon} G_{\varepsilon\varepsilon\varepsilon\varepsilon}(v, u),$$
$$v^{\bar{\Delta}} G_{\sigma\varepsilon\sigma\varepsilon}(u, v) = u^{\bar{\Delta}} G_{\sigma\varepsilon\sigma\varepsilon}(v, u), \qquad v^{\bar{\Delta}} G_{\sigma\sigma\varepsilon\varepsilon}(u, v) = u^{\Delta_\sigma} G_{\varepsilon\sigma\sigma\varepsilon}(v, u).$$
(For the fourth equation, comparing $\langle\sigma(x_1)\sigma(x_2)\varepsilon(x_3)\varepsilon(x_4)\rangle$ with $\langle\varepsilon(x_3)\sigma(x_2)\sigma(x_1)\varepsilon(x_4)\rangle$ yields the ratio $(x_{12}x_{34})^{2\Delta_\sigma}(x_{14}x_{23})^{-2\bar{\Delta}}(x_{13}x_{24})^{-\delta} = u^{\Delta_\sigma} v^{-\bar{\Delta}}$.) Antisymmetrizing and symmetrizing the fourth equation under $u \leftrightarrow v$ gives
$$\bigl(v^{\bar{\Delta}} G_{\sigma\sigma\varepsilon\varepsilon}(u, v) \mp u^{\bar{\Delta}} G_{\sigma\sigma\varepsilon\varepsilon}(v, u)\bigr) \pm \bigl(v^{\Delta_\sigma} G_{\varepsilon\sigma\sigma\varepsilon}(u, v) \mp u^{\Delta_\sigma} G_{\varepsilon\sigma\sigma\varepsilon}(v, u)\bigr) = 0.$$

Now introduce the symmetric coordinates around $z = \bar{z} = 1/2$:
$$z = \frac{1 + a + b}{2}, \qquad \bar{z} = \frac{1 + a - b}{2}, \qquad u = \frac{(1 + a)^2 - b^2}{4}, \qquad v = \frac{(1 - a)^2 - b^2}{4}.$$
Write $L_\gamma(a, b) := ((1 - a)^2 - b^2)^\gamma = 4^\gamma v^\gamma$ and define the rescaled block $\tilde{g}_{\Delta, \ell}^{-\delta, \delta} := 2^{-\delta} g_{\Delta, \ell}^{-\delta, \delta}$. Because $4^{-\Delta_\sigma} 2^{\delta} = 4^{-\Delta_\sigma} 2^{\Delta_\sigma - \Delta_\varepsilon} = 4^{-\bar{\Delta}}$, we have
$$4^{\bar{\Delta}} v^{\Delta_\sigma} g_{\Delta, \ell}^{-\delta, \delta} = L_{\Delta_\sigma}(a, b)\, \tilde{g}_{\Delta, \ell}^{-\delta, \delta}.$$
Since $a \mapsto -a$ exchanges $u \leftrightarrow v$ (and every block is even in $b$), for any function $H(a, b)$ holomorphic near $(0, 0)$ we have $\frac{1}{2}[a^m b^{2n}](H(a, b) - H(-a, b)) = [a^m b^{2n}] H(a, b)$ for odd $m$, and $\frac{1}{2}[a^m b^{2n}](H(a, b) + H(-a, b)) = [a^m b^{2n}] H(a, b)$ for even $m$. For an odd derivative order $\Lambda \ge 1$, set
$$\mathcal{I}_{\mathrm{odd}}(\Lambda) := \{(m, n) \in \mathbb{Z}_{\ge 0}^2 : m \text{ odd},\; m + 2n \le \Lambda\}, \qquad \mathcal{I}_{\mathrm{even}}(\Lambda) := \{(m, n) \in \mathbb{Z}_{\ge 0}^2 : m \text{ even},\; m + 2n \le \Lambda\},$$
with sizes $n_{\mathrm{o}} = n_{\mathrm{e}} = \frac{(\Lambda + 1)(\Lambda + 3)}{8}$ (so $n_{\mathrm{o}} = 10, 15, 21, 28$ for $\Lambda = 7, 9, 11, 13$, and total mixed dimension $4 n_{\mathrm{o}} + n_{\mathrm{e}} = 50, 75$ for $\Lambda = 7, 9$). Multiplying the five crossing equations by $\frac{1}{2} 4^{\Delta_\sigma}$, $\frac{1}{2} 4^{\Delta_\varepsilon}$, $\frac{1}{2} 4^{\bar{\Delta}}$, $\frac{1}{2} 4^{\bar{\Delta}}$, $\frac{1}{2} 4^{\bar{\Delta}}$ respectively, and extracting $[a^m b^{2n}]$ (justified by Lemma 1 below), a mixed functional $\alpha = (\alpha_1, \alpha_2, \alpha_3, \alpha_4, \alpha_5) \in \mathbb{Z}^{4 n_{\mathrm{o}} + n_{\mathrm{e}}}$ (with $\alpha_1, \alpha_2, \alpha_3, \alpha_4$ indexed by $\mathcal{I}_{\mathrm{odd}}(\Lambda)$ and $\alpha_5$ by $\mathcal{I}_{\mathrm{even}}(\Lambda)$) yields the exact sum rule
$$0 = I(\alpha) + \sum_{\mathcal{O}_+ \neq \mathbf{1}} \operatorname{tr}\!\bigl(P_{\mathcal{O}_+}\, \mathcal{M}_{\Delta, \ell}(\alpha)\bigr) + \sum_{\mathcal{O}_-} p_{\mathcal{O}_-}\, V^-_{\Delta, \ell}(\alpha), \tag{2.1}$$
where, writing $\langle \beta, H \rangle := \sum_{(m, n)} \beta_{m, n} [a^m b^{2n}] H(a, b)$,
$$I(\alpha) := \langle \alpha_1, L_{\Delta_\sigma}\rangle + \langle \alpha_2, L_{\Delta_\varepsilon}\rangle + \langle \alpha_4 + \alpha_5, L_{\bar{\Delta}}\rangle,$$
$$\mathcal{M}_{\Delta, \ell}(\alpha) := \begin{pmatrix} M_{11} & \tfrac{1}{2} C_{45} \\ \tfrac{1}{2} C_{45} & M_{22} \end{pmatrix}, \quad M_{11} = \langle \alpha_1, L_{\Delta_\sigma} g_{\Delta, \ell}^{0, 0}\rangle, \quad M_{22} = \langle \alpha_2, L_{\Delta_\varepsilon} g_{\Delta, \ell}^{0, 0}\rangle, \quad C_{45} = \langle \alpha_4 + \alpha_5, L_{\bar{\Delta}} g_{\Delta, \ell}^{0, 0}\rangle,$$
$$V^-_{\Delta, \ell}(\alpha) := (-1)^\ell \langle \alpha_3, L_{\bar{\Delta}} g_{\Delta, \ell}^{\delta, \delta}\rangle + \langle \alpha_4 - \alpha_5, L_{\Delta_\sigma} \tilde{g}_{\Delta, \ell}^{-\delta, \delta}\rangle.$$
(Here $\langle \alpha_4 \pm \alpha_5, H\rangle$ denotes $\langle \alpha_4, H\rangle \pm \langle \alpha_5, H\rangle$.) Under $(H_0)$, separating the unique isolated scalars $\varepsilon$ and $\sigma$ and writing $r = \lambda_{\varepsilon\varepsilon\varepsilon}/\lambda_{\sigma\sigma\varepsilon}$ (whenever $\lambda_{\sigma\sigma\varepsilon} \neq 0$), their combined contribution to (2.1) is $\lambda_{\sigma\sigma\varepsilon}^2\, q(r)$, where
$$q(r) := q_0 + q_1 r + q_2 r^2, \qquad q_0 = M_{11}(\Delta_\varepsilon, 0) + V^-_{\Delta_\sigma, 0}(\alpha), \quad q_1 = C_{45}(\Delta_\varepsilon, 0), \quad q_2 = M_{22}(\Delta_\varepsilon, 0).$$
For a single correlator $\langle\phi\phi\phi\phi\rangle$ ($\phi = \sigma$ or $\varepsilon$), setting $\alpha_2 = \alpha_3 = \alpha_4 = \alpha_5 = 0$ gives $0 = I_\phi(\alpha_1) + \sum_{\mathcal{O}_+ \neq \mathbf{1}} p_{\mathcal{O}_+} V_{\Delta, \ell}(\alpha_1)$ with $I_\phi(\alpha_1) = \langle \alpha_1, L_{\Delta_\phi}\rangle$ and $V_{\Delta, \ell}(\alpha_1) = \langle \alpha_1, L_{\Delta_\phi} g_{\Delta, \ell}^{0, 0}\rangle$.

### 2.3. Holomorphicity and termwise differentiation

**Lemma 1 (Termwise differentiation of the five crossing equations).** *Under $(A_0)$, for all five four-point functions $G_{\sigma\sigma\sigma\sigma}$, $G_{\varepsilon\varepsilon\varepsilon\varepsilon}$, $G_{\sigma\sigma\varepsilon\varepsilon}$, $G_{\varepsilon\sigma\sigma\varepsilon}$, and $G_{\sigma\varepsilon\sigma\varepsilon}$, the conformal block series (and each individual block's radial series) converge absolutely and uniformly on the closed complex polydisc $D := \{(\rho, \bar{\rho}) \in \mathbb{C}^2 : |\rho - r_*| \le 1/10,\; |\bar{\rho} - r_*| \le 1/10\}$. Consequently, every Taylor coefficient $[a^m b^{2n}]$ of the five crossing equations may be exchanged with the sum over primaries, and all series in (2.1) converge absolutely.*

*Proof.* Since $r_* = 3 - 2\sqrt{2}$ satisfies $171/1000 < r_* < 172/1000$ (as $2.828^2 = 7.997584 < 8 < 8.003241 = 2.829^2$), every $(\rho, \bar{\rho}) \in D$ satisfies $\operatorname{Re}\rho > 71/1000 > 0$, $\operatorname{Re}\bar{\rho} > 71/1000 > 0$, and $|\rho|, |\bar{\rho}| \le r_* + 1/10 < 7/25 =: R < 1$. Hence the principal branches of $\rho^\mu$ and $\bar{\rho}^\mu$ are holomorphic on an open neighborhood of $D$ for all $\mu \in \mathbb{R}$, and $1 \pm \rho, 1 \pm \bar{\rho}$ lie in the open right half-plane. From the generating function
$$(1 - 2 t \cos\theta + t^2)^{-1/2} = (1 - t e^{i\theta})^{-1/2}(1 - t e^{-i\theta})^{-1/2} = \left(\sum_{k=0}^{\infty} \frac{(1/2)_k}{k!} t^k e^{ik\theta}\right)\left(\sum_{m=0}^{\infty} \frac{(1/2)_m}{m!} t^m e^{-im\theta}\right),$$
every Legendre polynomial has the form $P_j(\cos\theta) = \sum_{m=0}^{j} c_{j, m} e^{i(j - 2m)\theta}$ with $c_{j, m} > 0$ and $\sum_{m=0}^{j} c_{j, m} = P_j(1) = 1$. Continuing from Euclidean $\bar{\rho} = \rho^*$ to independent $(\rho, \bar{\rho}) \in D$, each term $r^E e^{i(j - 2m)\theta}$ becomes $\rho^{(E + j - 2m)/2} \bar{\rho}^{(E - j + 2m)/2}$. For every non-identity unitary primary and every level $n \ge 0$, $|j - 2m| \le j \le \ell + n < \Delta + n = E$ (since $\Delta \ge 1/2$ for $\ell = 0$ and $\Delta \ge \ell + 1$ for $\ell \ge 1$), so both exponents $(E \pm (j - 2m))/2$ are strictly positive. Therefore, on $D$,
$$\left|\sum_{m=0}^{j} c_{j, m}\, \rho^{(E + j - 2m)/2} \bar{\rho}^{(E - j + 2m)/2}\right| \le \sum_{m=0}^{j} c_{j, m}\, R^{(E + j - 2m)/2} R^{(E - j + 2m)/2} = R^E.$$
Because $B_{n, j} \ge 0$ in both $g_{\Delta, \ell}^{0, 0}$ and $v^{\delta/2} g_{\Delta, \ell}^{-\delta, \delta}$ (summing over primaries with nonzero coupling, whose radial-quantization conformal blocks are finite with $B_{n, j} \ge 0$ by reflection positivity; cf. Lemma 2 below), for every $(\rho, \bar{\rho}) \in D$ we obtain
$$\bigl|g_{\Delta, \ell}^{0, 0}\bigr| \le g_{\Delta, \ell}^{0, 0}(z_R, z_R), \qquad \max\!\Bigl(\bigl|v^{\delta/2} g_{\Delta, \ell}^{-\delta, \delta}\bigr|,\, \bigl|g_{\Delta, \ell}^{\delta, \delta}\bigr|\Bigr) \le (1 - z_R)^\delta g_{\Delta, \ell}^{-\delta, \delta}(z_R, z_R),$$
where $z_R := z(R) = 175/256 \in (0, 1)$ corresponds to the separated Euclidean collinear configuration $(R, -R, -1, 1)$. By $(A_0)$, the nonnegative sums $\sum_{\mathcal{O}_+} p_{\mathcal{O}_+}^{ss} g_{\Delta, \ell}^{0, 0}(z_R, z_R)$, $\sum_{\mathcal{O}_+} p_{\mathcal{O}_+}^{ee} g_{\Delta, \ell}^{0, 0}(z_R, z_R)$, and $\sum_{\mathcal{O}_-} p_{\mathcal{O}_-} (1 - z_R)^\delta g_{\Delta, \ell}^{-\delta, \delta}(z_R, z_R)$ converge to the finite Euclidean values $G_{\sigma\sigma\sigma\sigma}(z_R^2, (1-z_R)^2)$, $G_{\varepsilon\varepsilon\varepsilon\varepsilon}(z_R^2, (1-z_R)^2)$, and $(1-z_R)^\delta G_{\varepsilon\sigma\sigma\varepsilon}(z_R^2, (1-z_R)^2)$. For $G_{\sigma\sigma\varepsilon\varepsilon}$, positive semidefiniteness of $P_{\mathcal{O}_+}$ gives $|p_{\mathcal{O}_+}^{se}| \le \sqrt{p_{\mathcal{O}_+}^{ss} p_{\mathcal{O}_+}^{ee}} \le \frac{1}{2}(p_{\mathcal{O}_+}^{ss} + p_{\mathcal{O}_+}^{ee})$, dominating its series by the average of the first two. By the Weierstrass M-test, all five series (after multiplying $v^{\delta/2} G_{\varepsilon\sigma\sigma\varepsilon}$ by the bounded holomorphic factor $v^{-\delta/2} = ((1 + \rho)/(1 - \rho))^\delta ((1 + \bar{\rho})/(1 - \bar{\rho}))^\delta$, where $\operatorname{Re}((1 + w)/(1 - w)) = (1 - |w|^2)/|1 - w|^2 > 0$ for $|w| < 1$) converge absolutely and uniformly on $D$ to holomorphic functions of $(\rho, \bar{\rho})$. Since $\rho(z)$ is holomorphic near $z = 1/2$ with $\rho(1/2) = r_*$, the map $(a, b) \mapsto (\rho((1+a+b)/2), \rho((1+a-b)/2))$ sends a sufficiently small closed polydisc $|a|, |b| \le \eta_0$ (invariant under $a \mapsto -a$, with $\eta_0 < 1/4$ so $\operatorname{Re}((1 - a)^2 - b^2) \ge 1 - 2|a| - |a|^2 - |b|^2 > 3/8 > 0$ and the principal branch of $L_\gamma(a, b)$ is holomorphic and bounded there) into the interior of $D$. Because each crossing identity holds on the totally real Euclidean slice $a \in (-\eta_0, \eta_0)$, $b \in i(-\eta_0, \eta_0)$ (where $\bar{z} = z^*$), it holds identically on $|a|, |b| \le \eta_0$ by the identity theorem. Cauchy's integral estimates then give $\sum_{\mathcal{O}} |[a^m b^{2n}] H_{\mathcal{O}}| \le \eta_0^{-(m+2n)} \sum_{\mathcal{O}} \sup_{|a|, |b| \le \eta_0} |H_{\mathcal{O}}| < \infty$, justifying termwise extraction of $[a^m b^{2n}]$ and absolute convergence of (2.1). $\square$

### 2.4. Unitarity-bound decoupling

Because the conformal blocks have simple poles at $(\Delta, \ell) = (1/2, 0)$ and (for $\delta \neq 0$) at $\tau = 1$, $\ell \ge 1$, our denominator-cleared positivity checks are open at those endpoints. The next lemma closes both endpoints analytically (compare [10, App. F, Lemma 14, p. 91] for the scalar case, cited strictly as context and not used as a premise).

**Lemma 2 (Unitarity-bound decoupling).** *Assume $(A_0)$.*
1. *(Scalar endpoint.) If $\mathcal{O}$ is a scalar primary of dimension $\Delta = 1/2$, then $\lambda_{\sigma\sigma\mathcal{O}} = 0$.*
2. *(Conserved-current endpoint.) If $J$ is a spin-$\ell$ ($\ell \ge 1$) STT primary of dimension $\Delta = \ell + 1$ and $\delta = \Delta_\sigma - \Delta_\varepsilon \neq 0$, then the three-point function $\langle J(x_1)\sigma(x_2)\varepsilon(x_3)\rangle$ vanishes identically at separated points, so $p_J = 0$ in $G_{\varepsilon\sigma\sigma\varepsilon}$ and $G_{\sigma\varepsilon\sigma\varepsilon}$.*

*Proof.* (1) For $x \in \mathbb{R}^3 \setminus \{0\}$ and $|x_3| > |x|$, conformal invariance gives
$$|x_3|^{2\Delta_\sigma} \langle \mathcal{O}(x)\sigma(0)\sigma(x_3)\rangle = \lambda_{\sigma\sigma\mathcal{O}}\, |x|^{-1/2} \left(\frac{|x - x_3|}{|x_3|}\right)^{-1/2}.$$
As $|x_3| \to \infty$, the right-hand side converges in $C^2$ on compact subsets of $\mathbb{R}^3 \setminus \{0\}$ to $\lambda_{\sigma\sigma\mathcal{O}} |x|^{-1/2}$. Since $\partial_x^2 \mathcal{O}(x) = 0$ at separated points, differentiating and passing to the limit gives $0 = \lambda_{\sigma\sigma\mathcal{O}}\, \partial_x^2 (|x|^{-1/2}) = -\frac{1}{4}\lambda_{\sigma\sigma\mathcal{O}} |x|^{-5/2}$ (using $\partial_x^2 |x|^p = p(p+1)|x|^{p-2}$ in $\mathbb{R}^3$), hence $\lambda_{\sigma\sigma\mathcal{O}} = 0$.

(2) In $d = 3$, the unique conformally invariant three-point structure of a spin-$\ell$ STT primary $J$ and two scalars $\sigma, \varepsilon$ is proportional to $(\hat{Z}_{\mu_1}\cdots \hat{Z}_{\mu_\ell} - \text{traces})\, x_{12}^{-(\Delta + \delta)} x_{13}^{-(\Delta - \delta)} x_{23}^{-(\Delta_\sigma + \Delta_\varepsilon - \Delta)}$, where $Z^\mu = x_{12}^\mu / x_{12}^2 - x_{13}^\mu / x_{13}^2$ and $\hat{Z}^\mu = Z^\mu / |Z|$ (no parity-odd structure exists because only the single vector $Z^\mu$ is available). Setting $x_1 = x \in \mathbb{R}^3 \setminus \{0\}$, $x_2 = 0$, contracting with an auxiliary vector $z \in \mathbb{C}^3$ via $J(x; z) := J_{\mu_1 \cdots \mu_\ell}(x) z^{\mu_1}\cdots z^{\mu_\ell}$, multiplying by $|x_3|^{2\Delta_\varepsilon}$, and sending $|x_3| \to \infty$ (with $C^1$-uniform convergence on compact subsets of $\mathbb{R}^3 \setminus \{0\}$), we obtain a symmetric traceless tensor $T_{\mu_1\cdots\mu_\ell}(x)$ with $\partial_{x_\mu} T^{\mu \mu_2 \cdots \mu_\ell}(x) = 0$ and
$$T(x; z) := T_{\mu_1\cdots\mu_\ell}(x) z^{\mu_1}\cdots z^{\mu_\ell} = \lambda\, (z \cdot x)^\ell (x^2)^{-\alpha} + z^2 h(x, z), \qquad \alpha := \frac{\Delta + \ell + \delta}{2},$$
where $z^2 := \sum_{\mu=1}^3 z_\mu^2$, $\lambda$ is the three-point coupling, and $h(x, z)$ is a polynomial in $z$ with smooth coefficients in $x \in \mathbb{R}^3 \setminus \{0\}$ (collecting the trace subtractions). Consider the Todorov differential operator (in general dimension $d$, specialized to $d = 3$ below)
$$D_z^\mu := \left(\frac{d}{2} - 1 + z \cdot \partial_z\right)\partial_{z_\mu} - \frac{1}{2} z^\mu \partial_z^2.$$
Because $T$ is symmetric and traceless, $\partial_z^2 T(x; z) = 0$, so $D_z^\mu T(x; z) = \ell(\ell + \frac{d}{2} - 2) T^{\mu \mu_2 \cdots \mu_\ell}(x) z_{\mu_2}\cdots z_{\mu_\ell}$, and hence $(\partial_x \cdot D_z) T(x; z) = 0$ identically on $(\mathbb{R}^3 \setminus \{0\}) \times \mathbb{C}^3$. Moreover, for any polynomial $g(z)$ homogeneous of degree $k$, $\partial_{z_\mu}(z^2 g) = 2 z^\mu g + z^2 \partial_{z_\mu} g$ has degree $k + 1$ and $\partial_z^2(z^2 g) = (2d + 4k) g + z^2 \partial_z^2 g$, so
$$D_z^\mu(z^2 g) = (d + 2k) z^\mu g - (d + 2k) z^\mu g + z^2\!\left[\left(\frac{d}{2} + k\right)\partial_{z_\mu} g - \frac{1}{2} z^\mu \partial_z^2 g\right] \in z^2 \mathbb{C}[z].$$
Since $z^2$ is independent of $x$, $(\partial_x \cdot D_z)(z^2 h(x, z))$ vanishes whenever $z^2 = 0$. On the first term,
$$D_z^\mu\bigl[(z \cdot x)^\ell (x^2)^{-\alpha}\bigr] = \ell\!\left(\ell + \frac{d}{2} - 2\right) x^\mu (z \cdot x)^{\ell - 1} (x^2)^{-\alpha} - \frac{1}{2}\ell(\ell - 1) z^\mu (z \cdot x)^{\ell - 2} (x^2)^{1 - \alpha},$$
where the second term is absent for $\ell = 1$. Applying $\partial_{x_\mu}$ (using Euler's identity $\partial_{x_\mu}[x^\mu (z\cdot x)^{\ell-1}(x^2)^{-\alpha}] = (d + \ell - 1 - 2\alpha)(z\cdot x)^{\ell-1}(x^2)^{-\alpha}$, and noting that $z^\mu \partial_{x_\mu}[(z\cdot x)^{\ell-2}(x^2)^{1-\alpha}] = (\ell - 2) z^2 (z\cdot x)^{\ell-3}(x^2)^{1-\alpha} + 2(1 - \alpha)(z\cdot x)^{\ell-1}(x^2)^{-\alpha}$, with the $z^2$ term absent for $\ell \le 2$) gives, for every $z \in \mathbb{C}^d$ with $z^2 = 0$,
$$\begin{aligned}
(\partial_x \cdot D_z)\bigl[(z \cdot x)^\ell (x^2)^{-\alpha}\bigr]
&= \ell\!\left[\left(\ell + \frac{d}{2} - 2\right)(d + \ell - 1 - 2\alpha) - (\ell - 1)(1 - \alpha)\right] (z \cdot x)^{\ell - 1} (x^2)^{-\alpha} \\
&= \frac{1}{2}\ell(\ell + d - 3)(\ell + d - 2 - \Delta - \delta)\, (z \cdot x)^{\ell - 1} (x^2)^{-\alpha},
\end{aligned}$$
since $(2\ell + d - 4)(d - 1 - \Delta - \delta) - (\ell - 1)(2 - \ell - \Delta - \delta) = (\ell + d - 3)(\ell + d - 2 - \Delta - \delta)$. Setting $d = 3$ and $\Delta = \ell + 1$ yields
$$0 = -\frac{1}{2}\lambda\, \ell^2 \delta\, (z \cdot x)^{\ell - 1} |x|^{-(2\ell + 1 + \delta)}$$
for all $x \in \mathbb{R}^3 \setminus \{0\}$ and $z \in \mathbb{C}^3$ with $z^2 = 0$. Evaluating at $x = (1, 0, 0)$ and $z = (1, i, 0)$ (so $z^2 = 0$, $z \cdot x = 1$, $|x| = 1$) gives $-\frac{1}{2}\lambda \ell^2 \delta = 0$. Since $\ell \ge 1$ and $\delta \neq 0$, we conclude $\lambda = 0$, and hence $p_J = 0$. (Stage 1h of `verify.py` also checks the polynomial factorization, the explicit 3D Cartesian expansion for $\ell = 1, 2, 3, 4$, and the $z^2$-ideal identity on $g = (z \cdot x)^k$ ($k = 0, 1, 2$) in exact rational arithmetic.) $\square$

---

## 3. Exact 3D Diagonal Volterra Recurrence, Uniform Bounds, and Transverse Casimir

### 3.1. Positive Volterra recurrence and uniform polynomial coefficient bounds

In $d = 3$ ($\varepsilon_{\mathrm{HOR}} := d/2 - 1 = 1/2$), the diagonal block $f(z) = g_{\Delta, \ell}^{\Delta_{12}, \Delta_{34}}(z, z)$ is of the form $z^\Delta \sum_{m \ge 0} a_m z^m$ with $a_0 = 1$, convergent for $|z| < 1$, and obeys the fourth-order Fuchsian ODE $D_z^{(4, 3)} f(z) = 0$ of Hogervorst–Osborn–Rychkov [4, eqs. (2.2), (2.4), (2.13a), (2.14), (2.16)]:
$$D_z^{(4, 3)} = (z - 1)^3 z^4 \frac{\mathrm{d}^4}{\mathrm{d}z^4} + (z - 1)^2 p_3(z) z^3 \frac{\mathrm{d}^3}{\mathrm{d}z^3} + (z - 1) p_2(z) z^2 \frac{\mathrm{d}^2}{\mathrm{d}z^2} + p_1(z) z \frac{\mathrm{d}}{\mathrm{d}z} + p_0(z),$$
with $a_{\mathrm{ext}} = -\frac{1}{2}\Delta_{12}$, $b_{\mathrm{ext}} = \frac{1}{2}\Delta_{34}$, $S = a_{\mathrm{ext}} + b_{\mathrm{ext}}$, $P = 2 a_{\mathrm{ext}} b_{\mathrm{ext}}$, $c_2 = \frac{1}{2}[\Delta(\Delta - 3) + \ell(\ell + 1)]$, and $c_4 = \ell(\ell + 1)(\Delta - 1)(\Delta - 2)$. Define the indicial polynomial
$$A(x) := (x - \Delta)(x + \Delta - 3)(x - \ell - 2)(x + \ell - 1).$$
With $\tau = \Delta - \ell$, we have $A(\Delta + n) = n(2\Delta + n - 3)(\tau + n - 2)(\Delta + \ell + n - 1)$, and with $u_x := (x - 1)(x - 2)$, $(x - \Delta)(x + \Delta - 3) = u_x - (\Delta - 1)(\Delta - 2)$ and $(x - \ell - 2)(x + \ell - 1) = u_x - \ell(\ell + 1)$, so $A(x) = u_x^2 - (2 c_2 + 2) u_x + c_4$.

**Theorem 1 (3D unequal-external diagonal Volterra recurrence and uniform bounds).** *Let $d = 3$, $\delta \in \mathbb{R}$, $\tau = \Delta - \ell$, and $z = 4r/(1 + r)^2$ for $r \in (0, 1)$ (and in a complex neighborhood of $r_*$).*
1. *(Exact operator identities.) For $S = 0$ and arbitrary $P, c_2, c_4, x$, in $\mathbb{Q}(r)[x, c_2, c_4, P]$,*
   $$-(1 + r)^6 r^{-x} D_z^{(4, 3)}\!\left[\frac{r^x}{1 - r^2}\right] = (1 + r)^2\bigl(A(x) - A(x + 1) r^2\bigr) + 8 P (x - 1) r \bigl[-(x - 1) + 2r + (x - 1) r^2\bigr]. \tag{3.1}$$
   *For $S = \delta$ and $P = \delta^2/2$ (i.e., $(\Delta_{12}, \Delta_{34}) = (-\delta, \delta)$), in $\mathbb{Q}(r)[x, c_2, c_4, \delta]$,*
   $$-(1 + r)^4 (1 - r)^2 (1 - z)^\delta r^{-x} D_z^{(4, 3)}\!\left[\frac{(1 - z)^{-\delta} r^x}{1 - r^2}\right] = (1 - r)^2\bigl(A(x) - A(x + 1) r^2\bigr) + 4\delta^2 (x - 1) r \bigl[-(x - 1) - 2r + (x - 1) r^2\bigr]. \tag{3.2}$$
2. *(Diagonal series and Volterra recurrence.) Define $(v_n)_{n \ge 0}$ with $v_{-1} := 0$, $v_0 := 1$ by the recurrence (for all $n \ge 1$)*
   $$A(\Delta + n)\, v_n = A(\Delta + n - 1)\, v_{n - 2} + 4\delta^2 (\Delta + n - 2)\!\left[(\Delta + n - 2) v_{n - 1} + 2 \sum_{k=0}^{n - 2} (\Delta + k - 1) v_k\right], \tag{3.3}$$
   *with $v_n := 0$ for all $n \ge 1$ in the special case $\delta = 0$, $\tau = 1$, $\ell \ge 0$. Then on each of the domains (i) $\delta = 0$, $\ell \in \mathbb{Z}_{\ge 0}$, $\tau \ge 1$; (ii) $\delta = 0$, $\ell = 0$, $\Delta \in (1/2, 1]$; (iii) $\delta^2 \le 5/4$, $\ell \in \mathbb{Z}_{\ge 1}$, $\tau > 1$; (iv) $\delta^2 \le 5/4$, $\ell = 0$, $\Delta > 1$; and (v) $\delta^2 \le 3/2$, $\ell = 0$, $\Delta \in (1/2, 1)$, the sequence $(v_n)$ is uniquely determined, $\sum_{n=0}^\infty v_n r^n$ converges absolutely for $|r| < 1$, and for all $r$ in a connected open neighborhood of $(0, 1)$ inside $\{r \in \mathbb{C} : |r| < 1,\; \operatorname{Re} r > 0,\; |z(r)| < 1\}$,*
   $$g_{\Delta, \ell}^{\delta, \delta}(z, z) = \frac{(4r)^\Delta}{1 - r^2} \sum_{n=0}^{\infty} (-1)^n v_n r^n, \qquad g_{\Delta, \ell}^{-\delta, \delta}(z, z) = (1 - z)^{-\delta} \frac{(4r)^\Delta}{1 - r^2} \sum_{n=0}^{\infty} v_n r^n. \tag{3.4}$$
   *At $\delta = 0$, $v_{2s+1} = 0$ and $v_{2s}$ reduces to the Rychkov–Yvernay ${}_4F_3$ formula [6, eqs. (3.6)–(3.10)].*
3. *(Uniform coefficient bounds, valid for all real $\ell \ge 0$ in the stated ranges and all $n \ge 0$.)*
   - *(a) Equal externals, $\delta = 0$, $\ell \ge 0$, $\tau \ge 1$: $0 \le v_n \le 1$ (with $v_{2s+1} = 0$).*
   - *(b) Equal-external scalar strip, $\delta = 0$, $\ell = 0$, $\Delta \in (1/2, 1]$: setting $w_n := (2\Delta - 1) v_n$, $0 \le w_n \le 1$ (with $w_0 = 2\Delta - 1$, $w_2 = (1 - \Delta)^2/(\Delta + 1) \le 1/6$, $w_{2s+1} = 0$).*
   - *(c) Unequal externals, $\delta^2 \le 5/4$: for $\ell = 0$ and $\Delta > 1$, $0 \le v_n \le (n + 1)^3$; for real $\ell \ge 1$ and $\tau > 1$, setting $\tilde{v}_n := \frac{\tau - 1}{\tau} v_n = (1 - s) v_n$ ($s = 1/\tau$), $0 \le \tilde{v}_n \le (n + 1)^3$.*
   - *(d) Unequal-external scalar strip, $\delta^2 \le 3/2$, $\ell = 0$, $\Delta \in (1/2, 1)$: setting $w_n := (2\Delta - 1) v_n$, $|w_n| \le (n + 1)^4$, with $w_0 = 2\Delta - 1$, $w_1 = 2\delta^2(2\Delta - 1)/\Delta$, and $w_2 = (\Delta + 2\delta^2 - 1)^2 / (\Delta + 1)$.*

*Proof.* (1) Write $\vartheta := z \frac{\mathrm{d}}{\mathrm{d}z}$. From $z = 4r/(1+r)^2$ we have $\frac{\mathrm{d}z}{z} = \frac{1-r}{r(1+r)}\mathrm{d}r$, so $\vartheta = \frac{1+r}{1-r} r \frac{\mathrm{d}}{\mathrm{d}r}$, and $z^k \frac{\mathrm{d}^k}{\mathrm{d}z^k} = \vartheta(\vartheta - 1)\cdots(\vartheta - k + 1)$ (specifically $\vartheta$, $\vartheta^2 - \vartheta$, $\vartheta^3 - 3\vartheta^2 + 2\vartheta$, $\vartheta^4 - 6\vartheta^3 + 11\vartheta^2 - 6\vartheta$). Moreover, $(1 - z)^\delta \vartheta [(1 - z)^{-\delta} h] = (\vartheta + \delta \frac{z}{1-z}) h$ with $\frac{z}{1-z} = \frac{4r}{(1-r)^2}$. Define $t_k(r) := r^{-x} (\vartheta + \delta \frac{4r}{(1-r)^2})^k [r^x / (1 - r^2)]$ (with $\delta = 0$ for (3.1)). We claim by induction on $k \ge 0$ that $t_k(r) = N_k(r) / ((1 - r)^{2k+1}(1 + r))$ where $N_k$ is a polynomial with $\deg_r N_k \le 2k$, $\deg_x N_k \le k$, and $\deg_\delta N_k \le k$. For $k = 0$, $N_0 = 1$. For the step $k \to k + 1$,
$$N_{k+1} = r\bigl[N_k'(1 - r^2) + (2k + 1) N_k (1 + r) - N_k (1 - r)\bigr] + x (1 - r^2) N_k + 4\delta r N_k,$$
which visibly has $\deg_r N_{k+1} \le 2k + 2$, $\deg_x N_{k+1} \le k + 1$, and $\deg_\delta N_{k+1} \le k + 1$. Thus $z^k \frac{\mathrm{d}^k}{\mathrm{d}z^k}$ contributes $M_k / ((1 - r)^{2k+1}(1 + r))$ with the same degree bounds. Since $z - 1 = -(1 - r)^2 / (1 + r)^2$ and $\deg_z p_k \le \min(3, 4 - k)$ [4, eq. (2.15)], multiplying $-(1 + r)^6 \cdot \text{ODE}$ by $(1 - r)^3(1 + r)$ clears every denominator and yields a polynomial of degree at most $8$ in $r$ (for $k = 4, 3, 2, 1, 0$, the $r$-degrees are bounded by $8, 2+6, 4+4, 6+2, 6+2 = 8$), degree at most $4$ in $x$, and degree at most $1$ in each of $c_2, c_4$. For (3.1) ($S = 0$), it has $\deg_P \le 1$, and the right-hand side times $(1 - r)^3(1 + r)$ has $\deg_r \le 8$; exact equality on the $15 \times 5 \times 2 \times 2 \times 2 = 600$-point rational grid in Stage 1b of `verify.py` (with $r \in \{k/8 : -7 \le k \le 7\} \subset (-1, 1)$) therefore proves (3.1) identically by multivariate polynomial uniqueness. For (3.2) ($S = \delta$, $P = \delta^2/2$, reflecting the HOR symmetry [4, eqs. (2.18)–(2.19)] with $z' = z/(z-1)$ sending $r \mapsto -r$ and $a_{\mathrm{ext}} \mapsto -a_{\mathrm{ext}}$), $\deg_\delta p_k \le 4 - k$ for $k = 0, 1, 2, 3$ (and $0$ for $k = 4$), so multiplying (3.2) by $(1 + r)^3(1 - r)$ yields polynomials on both sides with $\deg_r \le 8$, $\deg_x \le 4$, $\deg_{c_2} \le 1$, $\deg_{c_4} \le 1$, and $\deg_\delta \le 4$; exact equality on the $15 \times 5 \times 2 \times 2 \times 5 = 1500$-point rational grid in Stage 1c of `verify.py` proves (3.2) identically.

(2) Observe the generating-function identity for $|r| < 1$:
$$\frac{r\bigl[-(x - 1) + 2r + (x - 1) r^2\bigr]}{(1 + r)^2} = \sum_{j=1}^{\infty} \kappa_j(x)\, r^j, \qquad \kappa_1(x) = -(x - 1), \quad \kappa_j(x) = 2(-1)^j (x + j - 2)\;\; (j \ge 2).$$
Indeed, multiplying by $(1 + r)^2$: $\kappa_1 = -(x - 1)$, $\kappa_2 + 2 \kappa_1 = 2x - 2(x - 1) = 2$, $\kappa_3 + 2 \kappa_2 + \kappa_1 = -2(x + 1) + 4x - (x - 1) = x - 1$, and for every $j \ge 4$, $\kappa_j + 2 \kappa_{j-1} + \kappa_{j-2} = 2(-1)^j [(x + j - 2) - 2(x + j - 3) + (x + j - 4)] = 0$. Crucially, for $x = \Delta + k$ and $j = n - k$, $x + j - 2 = \Delta + n - 2$ is independent of $k$.

For $|r| < 1/6$ we have $|z(r)| \le \frac{4|r|}{(1 - |r|)^2} < \frac{24}{25} < 1$, so by [4, eq. (2.2)] both $(1 - r^2)(4r)^{-\Delta} g_{\Delta, \ell}^{\delta, \delta}(z(r), z(r)) = \sum_{k=0}^\infty (-1)^k v_k r^k$ and $(1 - r^2)(1 - z(r))^\delta (4r)^{-\Delta} g_{\Delta, \ell}^{-\delta, \delta}(z(r), z(r)) = \sum_{k=0}^\infty v_k^+ r^k$ are convergent power series near $r = 0$ with $v_0 = v_0^+ = 1$. For $(\delta, \delta)$ we have $a_{\mathrm{ext}} = -\delta/2$, $b_{\mathrm{ext}} = \delta/2$, $S = 0$, $P = -\delta^2/2$ ($8P = -4\delta^2$). Applying (3.1) termwise, dividing by $(1 + r)^2$, extracting $[r^n]$ ($n \ge 1$), and multiplying by $(-1)^n$ yields
$$A(\Delta + n) v_n - A(\Delta + n - 1) v_{n-2} - 4\delta^2 (\Delta + n - 2)^2 v_{n-1} - 8\delta^2 (\Delta + n - 2) \sum_{k=0}^{n-2} (\Delta + k - 1) v_k = 0,$$
which is (3.3). For $(-\delta, \delta)$, applying (3.2) termwise and dividing by $(1 - r)^2$ replaces $\kappa_j(x)$ by $(-1)^j \kappa_j(x)$ (since the right-hand side of (3.2) is the right-hand side of (3.1) at $P = -\delta^2/2$ with $r$ replaced by $-r$), yielding the identical recurrence (3.3) for $v_n^+$.

Check positivity of $A(\Delta + n) = n(2\Delta + n - 3)(\tau + n - 2)(\Delta + \ell + n - 1)$:
- On $\{\ell \ge 1, \tau > 1\}$ and $\{\ell = 0, \Delta > 1\}$: for all $n \ge 1$, $2\Delta + n - 3 > 0$, $\tau + n - 2 > 0$, and $\Delta + \ell + n - 1 > 0$, so $A(\Delta + n) > 0$.
- On $\{\ell = 0, \Delta \in (1/2, 1)\}$: $A(\Delta + 1) = 2\Delta(\Delta - 1)^2 > 0$, $A(\Delta + 2) = 2(2\Delta - 1)\Delta(\Delta + 1) > 0$, and for $n \ge 3$ all four factors are strictly positive ($2\Delta + n - 3 > n - 2 \ge 1$, $\Delta + n - 2 > 3/2$, $\Delta + n - 1 > 5/2$).
- On $\{\delta = 0, \tau = 1, \ell \in \mathbb{Z}_{\ge 0}\}$ (including $\ell = 0, \Delta = 1$): $A(\Delta + 1) = 0$, while $v_1 = 0$ by the even-$r$ symmetry of $g_{\Delta, \ell}^{0, 0}$ proved in §2.2 [3, §3, fns. 13–14]. For all $n \ge 2$, $2\Delta + n - 3 = 2\ell + n - 1 \ge 1$, $\tau + n - 2 = n - 1 \ge 1$, and $\Delta + \ell + n - 1 = 2\ell + n \ge 2$, so $A(\Delta + n) > 0$; since $A(\Delta + 1) = 0$ and $\delta = 0$, (3.3) forces $v_2 = 0$ and then $v_n = 0$ for all $n \ge 1$ (recovering $g_{\ell+1, \ell}^{0, 0}(z, z) = (4r)^{\ell+1}/(1 - r^2)$, matching [6, eq. (3.6)] up to the $4^\Delta$ normalization).

Thus $v_n$ and $v_n^+ = v_n$ are uniquely determined in all five domains. Once the polynomial bounds of part (3) are established, $\sum_{n \ge 0} (\pm 1)^n v_n r^n$ converges absolutely on the open unit disc $|r| < 1$. Because $z(r) \in (0, 1)$ for all $r \in (0, 1)$ and $z^{-\Delta} g_{\Delta, \ell}^{\pm\delta, \delta}(z, z)$ is holomorphic on $|z| < 1$, (3.4) holds on the connected open set containing $(0, 1)$ inside $\{r \in \mathbb{C} : |r| < 1,\; \operatorname{Re} r > 0,\; |z(r)| < 1\}$ (and in particular on a neighborhood of $r_*$, where $z(r_*) = 1/2$) by the identity theorem.

(3) At $n = 1$, (3.3) gives $2(\Delta - 1)(\tau - 1)(\Delta + \ell) v_1 = 4\delta^2 (\Delta - 1)^2$. Thus $v_1 = \frac{2\delta^2(\Delta - 1)}{(\tau - 1)(\Delta + \ell)}$ for $\ell \ge 1, \tau > 1$, and $v_1 = \frac{2\delta^2}{\Delta}$ for $\ell = 0, \Delta \in (1/2, 1) \cup (1, \infty)$.

For (a) ($\delta = 0, \ell \ge 0, \tau \ge 1$): if $\tau = 1$, $v_0 = 1$ and $v_n = 0$ ($n \ge 1$). If $\tau > 1$, $v_1 = 0$ so $v_{2s+1} = 0$, and for every $n \ge 2$,
$$0 \le \frac{A(\Delta + n - 1)}{A(\Delta + n)} = \frac{n - 1}{n} \cdot \frac{2\Delta + n - 4}{2\Delta + n - 3} \cdot \frac{\tau + n - 3}{\tau + n - 2} \cdot \frac{\Delta + \ell + n - 2}{\Delta + \ell + n - 1} \le \frac{n - 1}{n} < 1, \tag{3.5}$$
since each numerator is nonnegative ($\Delta \ge \tau \ge 1$, $n \ge 2$) and each denominator is strictly larger by $1$. Hence $0 \le v_{2s} \le v_0 = 1$.

For (b) ($\delta = 0, \ell = 0, \Delta \in (1/2, 1]$): at $\Delta = 1$, $w_0 = 1$ and $w_n = 0$ ($n \ge 1$). For $\Delta \in (1/2, 1)$, $w_0 = 2\Delta - 1 \in (0, 1)$, $w_{2s+1} = 0$, and $w_2 = (2\Delta - 1)\frac{A(\Delta + 1)}{A(\Delta + 2)} = \frac{(1 - \Delta)^2}{\Delta + 1} \in (0, 1/6)$ (since $(1 - \Delta)^2 < 1/4$ and $\Delta + 1 > 3/2$). For every $n \ge 3$, $(\Delta + n - 2)$ cancels between $A(\Delta + n - 1)$ and $A(\Delta + n)$, giving
$$0 < \frac{A(\Delta + n - 1)}{A(\Delta + n)} = \frac{n - 1}{n} \cdot \frac{2\Delta + n - 4}{2\Delta + n - 3} \cdot \frac{\Delta + n - 3}{\Delta + n - 1} < \frac{n - 1}{n} < 1, \tag{3.6}$$
because $2\Delta + n - 4 > n - 3 \ge 0$ and $\Delta + n - 3 > 1/2 > 0$. Thus $0 \le w_{2s} \le w_2 < 1/6 < 1$ for all $s \ge 1$.

For (c) ($\delta^2 \le 5/4$): let $u_n := v_n$ when $\ell = 0, \Delta > 1$, and $u_n := \tilde{v}_n = \frac{\tau - 1}{\tau} v_n$ when $\ell \ge 1, \tau > 1$. Because (3.3) is linear and homogeneous, $(u_n)$ satisfies (3.3). For the base cases: $0 < u_0 \le 1 = 1^3$; and for $\ell = 0, \Delta > 1$, $0 \le u_1 = 2\delta^2/\Delta \le 2\delta^2 \le 5/2 < 8 = 2^3$, while for $\ell \ge 1, \tau > 1$, $0 \le u_1 = \frac{2\delta^2}{\tau}\frac{\Delta - 1}{\Delta + \ell} \le 2\delta^2 \le 5/2 < 8 = 2^3$. For $n \ge 2$, every term on the right-hand side of (3.3) is nonnegative (since $\Delta > 1$ implies $0 < \Delta + k - 1 \le \Delta + n - 2$ for $0 \le k \le n - 2$), and we have (3.5) together with $\frac{\Delta + n - 2}{2\Delta + n - 3} < 1$, $\frac{\Delta + n - 2}{\Delta + \ell + n - 1} < 1$, and $\tau + n - 2 > n - 1$. Therefore
$$0 \le u_n \le \frac{n - 1}{n} u_{n - 2} + \frac{4\delta^2}{n(n - 1)}\!\left(u_{n - 1} + 2 \sum_{k=0}^{n - 2} u_k\right).$$
Assuming $0 \le u_k \le (k + 1)^3$ for $0 \le k \le n - 1$, using $4\delta^2 \le 5$ and $\sum_{k=0}^{n-2} (k + 1)^3 = \frac{1}{4}(n - 1)^2 n^2$, and writing $n = m + 2$ ($m \ge 0$), we compute
$$P_3(m) := n(n - 1)(n + 1)^3 - (n - 1)^5 - 5\!\left(n^3 + \frac{1}{2}(n - 1)^2 n^2\right) = 3 + 40 m + \frac{107}{2} m^2 + 26 m^3 + \frac{9}{2} m^4 > 0,$$
so $u_n \le (n + 1)^3$ by strong induction.

For (d) ($\delta^2 \le 3/2, \ell = 0, \Delta \in (1/2, 1)$): $w_n = (2\Delta - 1) v_n$ satisfies (3.3). We have $0 < w_0 = 2\Delta - 1 < 1 = 1^4$, $0 \le w_1 = (2 - 1/\Delta) 2\delta^2 \le 2\delta^2 \le 3 < 16 = 2^4$, and at $n = 2$,
$$A(\Delta + 2) w_2 = 2\Delta(\Delta - 1)^2 (2\Delta - 1) + 4\delta^2 \Delta \bigl[2\delta^2(2\Delta - 1) + 2(\Delta - 1)(2\Delta - 1)\bigr] = 2(2\Delta - 1)\Delta (\Delta + 2\delta^2 - 1)^2.$$
Dividing by $A(\Delta + 2) = 2(2\Delta - 1)\Delta(\Delta + 1) > 0$ gives $w_2 = (\Delta + 2\delta^2 - 1)^2 / (\Delta + 1)$. Since $\Delta + 2\delta^2 - 1 \in (-1/2, 3)$ and $\Delta + 1 > 3/2$, $0 \le w_2 < 9/(3/2) = 6 < 81 = 3^4$. For $n \ge 3$, cancel $(\Delta + n - 2) > 0$ in the second term of (3.3); note $|\Delta - 1| = 1 - \Delta < 1/2 < \Delta + n - 2$ and $0 < \Delta + k - 1 < \Delta + n - 2$ for $1 \le k \le n - 2$, while $\Delta + n - 2 < \Delta + n - 1$ and $2\Delta + n - 3 > n - 2 > 0$. Combining with (3.6) gives
$$|w_n| \le \frac{n - 1}{n} |w_{n - 2}| + \frac{4\delta^2}{n(n - 2)}\!\left(|w_{n - 1}| + 2 \sum_{k=0}^{n - 2} |w_k|\right).$$
Assuming $|w_k| \le (k + 1)^4$ for $0 \le k \le n - 1$, using $4\delta^2 \le 6$ and $S_4(K) := \sum_{j=1}^K j^4 = K(K+1)(2K+1)(3K^2 + 3K - 1)/30$ at $K = n - 1$, and writing $n = m + 3$ ($m \ge 0$), we compute
$$P_4(m) := n(n - 2)(n + 1)^4 - (n - 2)(n - 1)^5 - 6\bigl(n^4 + 2 S_4(n - 1)\bigr) = 46 + \frac{3002}{5} m + 724 m^2 + 348 m^3 + 77 m^4 + \frac{33}{5} m^5 > 0,$$
so $|w_n| \le (n + 1)^4$ by strong induction. (Both $P_3$ and $P_4$ and the $w_1, w_2$ identities are verified in exact rational arithmetic in Stages 1f–1g of `verify.py`.) $\square$

*Remark (comparison with [10, §10]).* In the unrefereed preprint [10, §10, Lemmas 11–12, pp. 73–75], unequal-external 3D diagonal coefficients are bounded geometrically by $C_0^{\mathrm{mix}} 3^m$ ($C_0^{\mathrm{mix}} = 1/4$ for $m \ge m_0$ in the pole-cleared normalization on $-11/10 \le \delta \le -2/5$, and up to $\delta = 0$ for the $(\delta, \delta)$ and $(\delta, -\delta)$ channels) using 280 Bernstein certificates (effective decay $(3 r_*)^m \approx 0.515^m$). Factoring out $(1 - r^2)^{-1}$ and $(1 - z)^{-\delta}$ in Theorem 1 reduces both channels to a single $O(N)$ recurrence with bare radial decay $r_*^n \approx 0.1716^n$ and purely analytic polynomial bounds $(n+1)^3$ and $(n+1)^4$, requiring zero external certificates. On $R_{\mathrm{Reeh}} = [0.5055, 0.540] \times [1.23, 1.55]$, $\delta \in [-1.0445, -0.69]$, so $\delta^2 \le (2089/2000)^2 = 4363921/4000000 < 5/4 < 3/2$.

### 3.2. Radial Taylor coefficients at $r_*$ and explicit tail bound

For a sequence $(u_n)_{n \ge 0}$ obeying $|u_n| \le (n + 1)^p$ ($p \in \{0, 3, 4\}$), let $F(r) := \sum_{n=0}^\infty u_n r^n$ (analytic on $|r| < 1$). Its $k$-th Taylor coefficient at $r_*$ is $f_k := \frac{1}{k!} F^{(k)}(r_*) = \sum_{n=k}^\infty u_n \binom{n}{k} r_*^{n - k}$. For any truncation order $N \ge \max(\Lambda, 2)$ and $0 \le k \le \Lambda$, write $f_k^{(N)} := \sum_{n=k}^N u_n \binom{n}{k} r_*^{n - k}$ and set $a_n := (n + 1)^p \binom{n}{k} r_*^{n - k}$. For all $n \ge n_1 := N + 1 > k$,
$$\frac{a_{n+1}}{a_n} = r_* \left(1 + \frac{1}{n + 1}\right)^p \left(1 + \frac{k}{n + 1 - k}\right) \le r_* \left(\frac{n_1 + 2}{n_1 + 1}\right)^p \frac{n_1 + 1}{n_1 + 1 - k} =: q_{N, k, p},$$
since both parenthesized factors decrease with $n$. Whenever $q_{N, k, p} < 1$ (explicitly verified in `arb` by `tail_bound_fk`),
$$\bigl|f_k - f_k^{(N)}\bigr| \le \sum_{n=N+1}^{\infty} a_n \le \frac{a_{N+1}}{1 - q_{N, k, p}} =: T_{N, k, p}, \tag{3.7}$$
and whenever $u_n \ge 0$ for all $n$ (as in $v_n$ for $\delta = 0$, $w_n$ for $\delta = 0$, and $v_n, \tilde{v}_n$ for $(-\delta, \delta)$ in Theorem 1(3c)), we have the one-sided enclosure $f_k - f_k^{(N)} \in [0, T_{N, k, p}]$.

### 3.3. Transverse Casimir recursion and weighted-degree separation

**Lemma 3 (Transverse Casimir recursion and weighted-degree bound).** *Let $g(a, b) = \sum_{n=0}^\infty g_n(a) b^{2n}$ be a $b$-even holomorphic solution near $(a, b) = (0, 0)$ of the 3D quadratic conformal Casimir equation $\Delta_2 g = c_2 g$ [1, eqs. (2.3)–(2.4); 4, eqs. (2.3), (2.5), (2.7)] with $S_{\mathrm{ext}} := a_{\mathrm{ext}} + b_{\mathrm{ext}}$ and $P_{\mathrm{ext}} := a_{\mathrm{ext}} b_{\mathrm{ext}}$ (so $(S_{\mathrm{ext}}, P_{\mathrm{ext}}) = (0, 0)$ for $(0, 0)$, $(0, -\delta^2/4)$ for $(\delta, \delta)$, and $(\delta, +\delta^2/4)$ for $(-\delta, \delta)$). Then for every $n \ge 0$,*
$$\begin{aligned}
4(n + 1)^2 P_0(a)\, g_{n+1}(a) = -\Bigl[&P_0 g_n'' + (2n Q_1 + R_0) g_n' + \bigl(2n(2n - 1) P_2 + 2n S_2 + C_0 - c_2\bigr) g_n \\
&+ \mathbf{1}_{n \ge 1}\bigl(P_2 g_{n-1}'' + (2(n - 1) Q_3 + R_2) g_{n-1}'\bigr)\Bigr],
\end{aligned} \tag{3.8}$$
*where $P_0(a) = \frac{1}{4}(1 + a - a^2 - a^3)$, $P_2(a) = -\frac{1}{4}(1 + 3a)$, $Q_1(a) = \frac{1}{2}(1 - 2a - 3a^2)$, $Q_3 = -\frac{1}{2}$, $R_0(a) = -(\frac{1}{2} S_{\mathrm{ext}} + \frac{3}{4})(1 + a)^2$, $R_2 = -(\frac{1}{2} S_{\mathrm{ext}} + \frac{1}{4})$, $S_2(a) = -(S_{\mathrm{ext}} + \frac{5}{4}) - (S_{\mathrm{ext}} + \frac{3}{4}) a$, and $C_0(a) = -P_{\mathrm{ext}}(1 + a)$. Moreover, if $g_0(a) = a^r$ ($r \in \mathbb{Z}_{\ge 0}$) and $g_n(a) = \sum_{j=0}^n g_{n, j}(a) c_2^j$, then $\operatorname{val}_a(g_{n, j}) \ge r - 2(n - j)$ for all $0 \le j \le n$. In particular, $[a^m] g_{n, j} = 0$ whenever $m + 2n \le \Lambda$ and $r + 2j > \Lambda$.*

*Proof.* With $z = (1 + a + b)/2$ and $\bar{z} = (1 + a - b)/2$, we have $\partial_z = \partial_a + \partial_b$ and $\partial_{\bar{z}} = \partial_a - \partial_b$. Substituting into $\Delta_2 = D_z + D_{\bar{z}} + \frac{z\bar{z}}{z - \bar{z}}[(1 - z)\partial_z - (1 - \bar{z})\partial_{\bar{z}}]$ with $D_z = z^2(1 - z)\partial_z^2 - (S_{\mathrm{ext}} + 1) z^2 \partial_z - P_{\mathrm{ext}} z$ (and $2\varepsilon_{\mathrm{HOR}} = 1$ in $d = 3$, matching $\varepsilon = d - 2 = 1, c = 0$ in [1, eqs. (2.3)–(2.4)]) gives $\Delta_2 = c_{aa}(\partial_a^2 + \partial_b^2) + c_{ab}\partial_a\partial_b + c_a \partial_a + c_b \partial_b + c_0$, where $c_{aa} = P_0 + P_2 b^2$, $c_{ab} = Q_1 b + Q_3 b^3$, $c_a = R_0 + R_2 b^2$, $b c_b = P_0 + S_2 b^2$, and $c_0 = C_0$ (all polynomial identities of degree $\le 3$ in $a, b$ and $\le 1$ in $S_{\mathrm{ext}}, P_{\mathrm{ext}}$, checked in exact rational arithmetic on a $4 \times 4 \times 2 \times 2 = 64$-point grid with $b \neq 0$ in Stage 1d of `verify.py`). Acting on $g(a, b) = \sum_{n \ge 0} g_n(a) b^{2n}$, note that $(\partial_b^2 + b^{-1}\partial_b) b^{2n+2} = [(2n+2)(2n+1) + (2n+2)] b^{2n} = 4(n+1)^2 b^{2n}$; extracting $[b^{2n}]$ from $(\Delta_2 - c_2) g = 0$ yields (3.8). Since $P_0(0) = 1/4 \neq 0$, (3.8) uniquely determines $g_{n+1}$ as a power series in $a$ (and $[a^m] g_n$ for $m \le \Lambda - 2n$ depends only on $[a^r] g_0$ for $r \le \Lambda$).

For the valuation bound (with $\operatorname{val}_a(0) = +\infty$), the base case $n = j = 0$ is $\operatorname{val}_a(a^r) = r$. Assuming the bound through $n$, in (3.8) the coefficient of $c_2^j$ in $g_{n+1}$ receives contributions from: $g_{n, j}'', g_{n, j}', g_{n, j}$ (if $j \le n$), of valuation $\ge r - 2(n - j) - 2 = r - 2(n + 1 - j)$; $g_{n-1, j}'', g_{n-1, j}'$ (if $n \ge 1, j \le n - 1$), of valuation $\ge r - 2(n - 1 - j) - 2 = r - 2(n - j) > r - 2(n + 1 - j)$; and $g_{n, j-1}$ (if $j \ge 1$), of valuation $\ge r - 2(n - j + 1) = r - 2(n + 1 - j)$. Dividing by $4(n+1)^2 P_0(a)$ preserves $\operatorname{val}_a$ since $P_0(0) = 1/4 \neq 0$. Thus $[a^m] g_{n, j} \neq 0$ with $m + 2n \le \Lambda$ implies $m \ge r - 2(n - j)$, i.e., $r + 2j \le m + 2n \le \Lambda$. $\square$

Applying Lemma 3 to the stripped diagonal block $h_0(a) := (4 r_*)^{-\Delta} g_0(a)$ (with extra factor $(1 - a)^{e_{\mathrm{ext}}}$, where $e_{\mathrm{ext}} = 0$ for $g^{0, 0}$ and $g^{\delta, \delta}$, and $e_{\mathrm{ext}} = -\delta$ for $\tilde{g}^{-\delta, \delta} = 2^{-\delta} g^{-\delta, \delta}$ since $(1 - z)^{-\delta} = 2^\delta (1 - a)^{-\delta}$ at $z = (1 + a)/2$), we write $\rho(a) := \rho((1 + a)/2)$, $\delta\rho(a) := \rho(a) - r_*$, and $\ell_\rho(a) := \log(\rho(a)/r_*)$. Both $\delta\rho(0) = 0$ and $\ell_\rho(0) = 0$, so
$$h_0(a) = \frac{(1 - a)^{e_{\mathrm{ext}}}}{1 - \rho(a)^2} \sum_{k=0}^{\Lambda} f_k\, (\delta\rho(a))^k \sum_{i=0}^{\Lambda - k} \frac{\Delta^i}{i!} (\ell_\rho(a))^i + O(a^{\Lambda + 1}).$$
Because $\operatorname{val}_a((\delta\rho)^k \ell_\rho^i) \ge i + k$, Lemma 3 implies that for any functional $\beta$ supported on $m + 2n \le \Lambda$ and any leg exponent $\gamma$, the stripped contraction splits exactly into
$$(4 r_*)^{-\Delta} \langle \beta, L_\gamma g_{\Delta, \ell} \rangle = \sum_{k=0}^{\Lambda} f_k \sum_{\substack{i, j \ge 0 \\ i + 2j \le \Lambda - k}} C_{k, i, j}(\delta, \gamma)\, \Delta^i c_2^j, \tag{3.9}$$
where $C_{k, i, j}(\delta, \gamma)$ is completely independent of $(\Delta, \ell)$ and depends smoothly on $(\delta, \gamma)$ (with $g_{\Delta, \ell}$ standing for $\tilde{g}_{\Delta, \ell}^{-\delta, \delta}$ in the $(-\delta, \delta)$ channel). (Note also that $L_\gamma(a, b) = \sum_{n \ge 0} \binom{\gamma}{n} (-1)^n (1 - a)^{2(\gamma - n)} b^{2n}$ and $\partial_\gamma L_\gamma = L_\gamma \log((1 - a)^2 - b^2)$ with $\log((1 - a)^2 - b^2) = 2\log(1 - a) - \sum_{n \ge 1} \frac{b^{2n}}{n(1 - a)^{2n}}$, giving exact arbitrary-order Taylor jets of $L_\gamma$ in $\gamma$.)

---

## 4. Rigorous Compactification and Continuous-Box Certification

### 4.1. Single-chart compactification of the entire spectrum

Fix an even integer spin cutoff $\ell_* \ge 4$. We partition the continuum without omitting any primary, multiplying each sector by a strictly positive prefactor (recall $(4 r_*)^\Delta > 0$):

1. **Fixed spin $\ell$ with $\tau \ge 1$ (or $\tau > 1$):** Set $s := 1/\tau \in (0, 1]$, $t := \tau/\Delta = (1 + \ell s)^{-1}$, and $u := 1/\Delta = s t$ (for $\ell \ge 1$, $u = (1 - t)/\ell$ avoids interval cancellation). Then $s\Delta = 1 + \ell s$ and $s^2 c_2 = \frac{1}{2} + \frac{2\ell - 3}{2} s + \ell(\ell - 1) s^2$. Multiplying (3.9) by $s^\Lambda > 0$ converts each $\sum_{i, j} C_{k, i, j} \Delta^i c_2^j$ into a polynomial $P_k(s) = \sum_{i, j} C_{k, i, j} s^{\Lambda - i - 2j} (1 + \ell s)^i (s^2 c_2)^j$ of degree at most $\Lambda$. The closed intervals certified are:
   - $\ell = 0$, $\Delta \ge 3$: $s \in [0, 1/3]$ (and for single-correlator exclusion on $[\Delta_0, \Delta_1] \subset [1, \infty)$, $s \in [1/\Delta_1, 1/\Delta_0]$);
   - $\mathbb{Z}_2$-even $\ell = 2$: $s \in [0, 1]$ under $(H_0)$ or $(H_\varepsilon)$; or $\{s = 1\}$ ($\Delta = 3$) together with $s \in [0, 2/7]$ ($\Delta \ge 11/2$) under $(H_1)$;
   - $\mathbb{Z}_2$-even $\ell \in \{4, 6, \dots, \ell_* - 2\}$: $s \in [0, 1]$;
   - $\mathbb{Z}_2$-odd $\ell \in \{1, 2, \dots, \ell_* - 1\}$: $s \in [0, 1]$, multiplied by the extra factor $1 - s = (\tau - 1)/\tau > 0$ (for all $\tau > 1$, i.e., $s \in (0, 1)$), using $\tilde{v}_n$ of Theorem 1(3c). The endpoint $\tau = 1$ ($s = 1$) is excluded by Lemma 2(2) since $\delta \neq 0$.

2. **Equal-external scalar strip $\ell = 0$, $\Delta \in (1/2, 1]$ (used for single-correlator exclusion tiles):** Multiply (3.9) by $2\Delta - 1 > 0$ and certify directly on $\Delta \in [\Delta_0, \Delta_1] \subset [1/2, 1]$ using $w_n$ of Theorem 1(3b) (with $P_k(\Delta) = \sum_{i, j} C_{k, i, j} \Delta^i (\Delta(\Delta - 3)/2)^j$ of degree at most $\Lambda$). Positivity on $[\Delta_0, \Delta_1]$ proves $V_{\Delta, 0}(\alpha_1) > 0$ for all $\Delta \in [\Delta_0, \Delta_1] \cap (1/2, 1]$; the endpoint $\Delta = 1/2$ is handled by Lemma 2(1).

3. **Infinite-spin, infinite-twist tail $\{\ell \ge \ell_*,\; \tau \ge 1\}$ (both even and odd):** Map the entire unbounded quadrant (including all real $\ell \ge \ell_*$, hence every integer $\ell \ge \ell_*$) into $[0, 1]^2$ via
   $$s := \frac{1}{\tau} \in (0, 1], \qquad \xi := \frac{\tau + \ell_*}{\tau + \ell} \in (0, 1].$$
   With $q := 1 + \ell_* s \ge 1$, we have $t = \tau/\Delta = \xi/q$, $u = 1/\Delta = s\xi/q = \xi(1 - q^{-1})/\ell_*$, and $w := \ell/\Delta = 1 - t = (q - \xi)/q$. Multiplying (3.9) by $(s\xi)^\Lambda = (q u)^\Lambda > 0$ turns each $\sum_{i, j} C_{k, i, j} \Delta^i c_2^j$ into a bivariate polynomial
   $$P_k(s, \xi) = \sum_{i, j} C_{k, i, j}\, (s\xi)^{\Lambda - i - 2j}\, q^i\, \bigl(\tfrac{1}{2}[q(q - 3 s\xi) + (q - \xi)(q - \xi + s\xi)]\bigr)^j$$
   of degree at most $\Lambda$ in $s$ and at most $\Lambda$ in $\xi$ (since $(\Lambda - i - 2j) + i + 2j = \Lambda$ in $s$ and $(\Lambda - i - 2j) + 2j = \Lambda - i \le \Lambda$ in $\xi$). No diagonal split is needed, and the prefactor $(s\xi)^\Lambda$ is strictly positive at every finite $(\tau, \ell)$ in the quadrant. For the $\mathbb{Z}_2$-odd tail we also multiply by $1 - s > 0$ (for $\tau > 1$, with $\tau = 1$ excluded by Lemma 2(2)) and certify *both* sign choices $(-1)^\ell \in \{+1, -1\}$ on $[0, 1]^2$.

In $(s, t, u)$ coordinates, multiplying (3.3) by $u^2 s$ gives $\hat{A}_n := u^2 s A(\Delta + n) = n(2 + (n - 3) u)(1 + (n - 2) s)(2 - t + (n - 1) u)$. Because $s, t, u \in [0, 1]$ on every domain above, all three factors $d_1 = 2 + (n - 3) u \ge 1$, $d_2 = 1 + (n - 2) s \ge 1$, and $d_3 = 2 - t + (n - 1) u \ge 1$ are strictly positive for all $n \ge 2$ (including on the boundary faces $s = 0$, $\xi = 0$, and $s = 1$), so $f_k^{(N)}$ is a smooth rational function of $(s, t, u, \delta^2)$ on the entire closed chart, computed via
$$\frac{\hat{A}_{n-1}}{\hat{A}_n} = \frac{n - 1}{n}\left(1 - \frac{u}{d_1}\right)\left(1 - \frac{s}{d_2}\right)\left(1 - \frac{u}{d_3}\right), \qquad \frac{u^2 s \cdot 4\delta^2 (\Delta + n - 2)(\Delta + k - 1)}{\hat{A}_n} = \frac{4\delta^2}{n} \frac{s}{d_2} \frac{1 + (n - 2) u}{d_1} \frac{1 + (k - 1) u}{d_3},$$
with initial values $(\tilde{v}_0, \tilde{v}_1) = (1 - s,\; 2\delta^2 s(1 - u)/(2 - t))$ for cleared $\ell \ge 1$ (note $2 - t \ge 1$) and $(v_0, v_1) = (1,\; 2\delta^2 u)$ for $\ell = 0$, $\Delta \ge 3$.

### 4.2. Soundness of the interval Taylor–Bernstein and 4-corner certifier

**Lemma 4 (Soundness of continuous-box certification).** *Let $B = [\Delta_{\sigma, 0}, \Delta_{\sigma, 1}] \times [\Delta_{\varepsilon, 0}, \Delta_{\varepsilon, 1}]$ satisfy $1/2 < \Delta_{\sigma, 0} \le \Delta_{\sigma, 1} < 1 \le \Delta_{\varepsilon, 0} \le \Delta_{\varepsilon, 1}$ and $\max((\Delta_{\sigma, 0} - \Delta_{\varepsilon, 1})^2, (\Delta_{\sigma, 1} - \Delta_{\varepsilon, 0})^2) \le 5/4$. Whenever `certify_mixed_tile` returns `True` for $(\alpha, B, [r_0, r_1])$ (with `spin2_gap=None`), then for every $(\Delta_\sigma, \Delta_\varepsilon) \in B$:*
- *$I(\alpha) > 0$, and $q(r) > 0$ for all $r \in [r_0, r_1]$;*
- *$\mathcal{M}_{\Delta, \ell}(\alpha) \succ 0$ for all $(\Delta, \ell)$ with $\ell = 0, \Delta \ge 3$ or $\ell \in 2\mathbb{Z}_{\ge 1}, \Delta \ge \ell + 1$;*
- *$V^-_{\Delta, \ell}(\alpha) > 0$ for all $(\Delta, \ell)$ with $\ell = 0, \Delta \ge 3$ or $\ell \in \mathbb{Z}_{\ge 1}, \Delta > \ell + 1$.*

*Analogously, whenever `certify_single_tile` returns `True` for $\alpha_1$ on $[\Delta_{\phi, 0}, \Delta_{\phi, 1}] \subset [1/2, \infty)$ (with `scalar_gap = 3` and optional `spin2_gap = 11/2`), then for every $\Delta_\phi \in [\Delta_{\phi, 0}, \Delta_{\phi, 1}]$ we have $V_{\Delta, \ell}(\alpha_1) > 0$ on all continuum primaries ($\ell = 0, \Delta \ge 3$; $\ell = 2, \Delta \ge 3$ or $\Delta \in \{3\} \cup [11/2, \infty)$; even $\ell \ge 4, \Delta \ge \ell + 1$), and: in mode `exclude`, $I_\phi(\alpha_1) > 0$ and (when $[\Delta_0, \Delta_1] \subset [1/2, \infty)$ is supplied) $V_{\Delta, 0}(\alpha_1) > 0$ for all $\Delta \in [\Delta_0, \Delta_1] \cap (1/2, \infty)$; in mode `upper` (resp. `lower`) with bound $M$ and $\Delta_0 \ge 1$ (or $\Delta_{\phi, 0} \ge 1$ when `same_ext=True`), $I_\phi(\alpha_1) + M V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$ and $V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$ (resp. $-V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$) for all $\Delta_\varepsilon \in [\Delta_0, \Delta_1]$ (or $\Delta_\varepsilon = \Delta_\phi$ when `same_ext=True`).*

*Proof.* Every numerical operation in `verify.py` uses rigorous `flint.arb` ball arithmetic (where `x > 0` returns `True` only if every real number in the ball `x` is strictly positive, and `x.is_zero()` / `x == 0` returns `True` only if `x` is the exact singleton $\{0\}$). Every adaptive bisection starts from the full closed domain, splits each rejected node into two closed halves sharing an exact rational midpoint, and enforces `leaves == splits + 1` upon termination, so the accepted leaves cover the full domain. It suffices to verify soundness on a single accepted leaf at any physical primary point (where $s \in (0, 1]$, or $s \in (0, 1)$ for cleared $\ell \ge 1$, $\xi \in (0, 1]$ in the tail, and $\Delta \in (1/2, 1]$ in the scalar strip, so $f_k$ is well defined and Theorem 1(3) applies).

*1. Frozen-point interval Bernstein and de Casteljau principle.* On a 1D subinterval $[s_0, s_1]$ ($s = s_0 + h y$, $y \in [0, 1]$), for any fixed $y \in [0, 1]$ and each $k$, Taylor's theorem of order $m$ (with $m = 2$, or direct point evaluation when $s_0 = s_1$ as at $s = 1$ for $\Delta = 3, \ell = 2$) applied to the smooth finite sum $f_k^{(N)}$ gives $f_k^{(N)}(s_0 + h y) = \sum_{j=0}^{m-1} \frac{h^j}{j!} (f_k^{(N)})^{(j)}(s_0) y^j + \frac{h^m}{m!} (f_k^{(N)})^{(m)}(\eta_k) y^m$ for some $\eta_k \in [s_0, s_1]$; adding the exact remainder $f_k(s) - f_k^{(N)}(s)$ (enclosed by (3.7)) to the constant term yields real numbers $c_{k, j} \in \mathbf{c}_{k, j}$ (the computed `arb` balls) such that $f_k(s_0 + h y) = \sum_{j=0}^m c_{k, j} y^j$. On a 2D subbox $[s_0, s_1] \times [\xi_0, \xi_1]$ ($s = s_0 + h_s y$, $\xi = \xi_0 + h_\xi z$, $(y, z) \in [0, 1]^2$), the mean value theorem gives $f_k^{(N)}(s, \xi) = f_k^{(N)}(s_0, \xi_0) + y\, h_s \partial_s f_k^{(N)}(\eta_s, \eta_\xi) + z\, h_\xi \partial_\xi f_k^{(N)}(\eta_s, \eta_\xi)$ for some $(\eta_s, \eta_\xi)$ in the subbox, plus the tail ball in the constant term. Shifting each $P_k$ to $[0, 1]$ (or $[0, 1]^2$), multiplying by these frozen real Taylor polynomials, and applying the monomial-to-Bernstein identity $y^j = \sum_{i=j}^d \frac{\binom{i}{j}}{\binom{d}{j}} B_i^d(y)$ (where $B_i^d(y) = \binom{d}{i} y^i (1 - y)^{d - i} \ge 0$, $\sum_i B_i^d(y) = 1$) produces a real polynomial $Q(Y)$ whose value at $Y = y$ equals the exact function value and whose Bernstein coefficients lie in the computed `arb` Bernstein matrix $\mathbf{B}$. De Casteljau subdivision ($b_i^L = 2^{-i}\sum_{j=0}^i \binom{i}{j} b_j$, $b_i^R = 2^{-(d-i)}\sum_{j=i}^d \binom{d-i}{j-i} b_j$) preserves enclosure of the Bernstein coefficients on $[0, 1/2]$ and $[1/2, 1]$; hence if `bern1_pos` (or `bern2_pos`) returns `1`, then $Q(y) > 0$. Likewise, for three real polynomials with Bernstein coefficients in $\mathbf{B}_1, \mathbf{B}_2, \mathbf{B}_c$, the identity $B_i^d B_j^d = \frac{\binom{d}{i}\binom{d}{j}}{\binom{2d}{i+j}} B_{i+j}^{2d}$ (and its tensor product in 2D) shows that `bern1_det` (and `bern2_det`) encloses the Bernstein coefficients of $4 Q_1 Q_2 - Q_c^2$.

*2. External-dimension Taylor expansion and 4-corner convexity.* On a subbox $B' = [\Delta_{\sigma, 0}', \Delta_{\sigma, 1}'] \times [\Delta_{\varepsilon, 0}', \Delta_{\varepsilon, 1}']$, write $\Delta_\sigma = \Delta_{\sigma, m} + h_\sigma u_\sigma$ and $\Delta_\varepsilon = \Delta_{\varepsilon, m} + h_\varepsilon u_\varepsilon$ with $(u_\sigma, u_\varepsilon) \in [-1, 1]^2$, $\delta_m = \Delta_{\sigma, m} - \Delta_{\varepsilon, m}$, $h_\delta = h_\sigma + h_\varepsilon$, and $h_b = (h_\sigma + h_\varepsilon)/2$ (note $\bar{\Delta} - \bar{\Delta}_m = \frac{1}{2}(h_\sigma u_\sigma + h_\varepsilon u_\varepsilon) = h_b u_b$ with $u_b \in [-1, 1]$ when $h_b > 0$). For any smooth function $\Phi(\Delta_\sigma, \Delta_\varepsilon)$, Taylor's theorem with integral remainder along $\gamma(t) = x_m + t(h_\sigma u_\sigma, h_\varepsilon u_\varepsilon)$ gives
$$\Phi(x_m + v) = \Phi(x_m) + u_\sigma \Phi_\sigma + u_\varepsilon \Phi_\varepsilon + u_\sigma^2 \Phi_{\sigma\sigma} + u_\varepsilon^2 \Phi_{\varepsilon\varepsilon} + u_\sigma u_\varepsilon \Phi_{\sigma\varepsilon},$$
where $\Phi_{\sigma\sigma} = \int_0^1 2(1-t) \cdot \frac{1}{2} h_\sigma^2 \partial_\sigma^2 \Phi(\gamma(t))\,\mathrm{d}t$, $\Phi_{\varepsilon\varepsilon} = \int_0^1 2(1-t) \cdot \frac{1}{2} h_\varepsilon^2 \partial_\varepsilon^2 \Phi(\gamma(t))\,\mathrm{d}t$, and $\Phi_{\sigma\varepsilon} = \int_0^1 2(1-t) \cdot h_\sigma h_\varepsilon \partial_\sigma \partial_\varepsilon \Phi(\gamma(t))\,\mathrm{d}t$. Because $2(1-t)\,\mathrm{d}t$ is a probability measure on $[0, 1]$ and $h_\sigma h_\varepsilon \partial_\sigma \partial_\varepsilon \Phi = \frac{1}{2}([\tau^2]\Phi(x + \tau(h_\sigma, h_\varepsilon)) - [\tau^2]\Phi(x + \tau(h_\sigma, -h_\varepsilon)))$, these three integrals lie in the `arb` balls computed by evaluating the second-order jets on $B'$. Also `mat_u01` ($x \cup 0$) encloses $\lambda x$ for all $\lambda \in [0, 1]$ (such as $u_\sigma^2, u_\varepsilon^2, u_b^2$), and `mat_pm1` ($x \cup (-x)$) encloses $\lambda x$ for all $\lambda \in [-1, 1]$ (such as $u_\sigma u_\varepsilon$).

- *Even sector (and single-correlator continuum):* Here $f_k$ is independent of $(\Delta_\sigma, \Delta_\varepsilon)$. Fixing $(y, u_\sigma, u_\varepsilon)$ (or $(y, z, u_\sigma, u_\varepsilon)$), the exact rescaled matrix has the form $\mathcal{M} = \mathcal{M}_0 + u_\sigma \mathcal{M}_\sigma + u_\varepsilon \mathcal{M}_\varepsilon + \mathcal{R}$ with frozen real remainder $\mathcal{R}$ lying in the `mat_u01` remainder balls. Because the map $(s_1, s_2) \mapsto \mathcal{M}_0 + s_1 \mathcal{M}_\sigma + s_2 \mathcal{M}_\varepsilon + \mathcal{R}$ is affine and the cone of $2 \times 2$ real symmetric positive definite matrices is convex, positive definiteness at all four corners $(s_1, s_2) \in \{-1, 1\}^2$ (verified via Sylvester's criterion $M_{11} > 0$ and $4 M_{11} M_{22} - C_{45}^2 > 0$, which also implies $M_{22} > 0$) implies $\mathcal{M} \succ 0$ at $(u_\sigma, u_\varepsilon)$. (In the single-correlator case, the two endpoints $s_1 \in \{-1, 1\}$ suffice.)

- *Odd sector:* Since $\delta_B \subset (-\infty, 0)$ (as $\Delta_{\sigma, 1} < 1 \le \Delta_{\varepsilon, 0}$), $\delta \neq 0$ and $\delta^2 \in \delta_B^2 \subset [0, 5/4]$. For each odd channel, $C(\delta, \gamma)$ (and hence $P$) is expanded in `_ensure_odd` to second order at the exact midpoint $x_m$ (so $P_{\sigma\sigma}, P_{\varepsilon\varepsilon}, P_{\sigma\varepsilon}$ are evaluated at $x_m$ rather than on $B'$) plus its third-order bidegree integral remainder: writing $\delta - \delta_m = h_\delta u_\delta$ and $\gamma - \gamma_m = h_\gamma u_\gamma$ with $u_\delta, u_\gamma \in [-1, 1]$ (where $(\gamma, h_\gamma) = (\bar{\Delta}, h_b)$ for $(\delta, \delta)$ and $(\Delta_\sigma, h_\sigma)$ for $(-\delta, \delta)$, taking $u_\gamma = 0$ if $h_\gamma = 0$), Taylor's theorem along $x_m + t v$ gives
  $$P = P_0 + u_\sigma P_\sigma + u_\varepsilon P_\varepsilon + u_\sigma^2 P_{\sigma\sigma} + u_\varepsilon^2 P_{\varepsilon\varepsilon} + u_\sigma u_\varepsilon P_{\sigma\varepsilon} + \sum_{p=0}^{3} u_\delta^{3 - p} u_\gamma^p R_{3 - p, p},$$
  where $R_{3 - p, p} = \int_0^1 3(1 - t)^2 \cdot \frac{h_\delta^{3 - p} h_\gamma^p}{(3 - p)!\, p!} \partial_\delta^{3 - p} \partial_\gamma^p P(\delta_m + t(\delta - \delta_m), \gamma_m + t(\gamma - \gamma_m))\,\mathrm{d}t$ (since $\frac{1}{3!}\binom{3}{p} = \frac{1}{(3-p)!\, p!}$ and $3(1 - t)^2\,\mathrm{d}t$ is a probability measure on $[0, 1]$), enclosed by evaluating the bidegree-$(3 - p, p)$ unit-slope jet on $(\delta_B, \gamma_B)$ and scaling by $h_\delta^{3 - p} h_\gamma^p$. In `fk_un_1d` and `fk_un_2d`, expanding $f_k^{(N)}(s_0; \delta^2) = f_k^{(N)}(s_0; \delta_m^2) + (\delta^2 - \delta_m^2) g_k$ (and at $(s_0, \xi_0)$ in 2D) by the mean value theorem (with $g_k = \partial_{\delta^2} f_k^{(N)}(s_0; \zeta_k)$, resp. $\partial_{\delta^2} f_k^{(N)}(s_0, \xi_0; \zeta_k)$, $\zeta_k \in \delta_B^2$), and including the radial tail remainder and the higher $s$- (and $\xi$-) derivative terms (evaluated at $\delta_B^2$) inside $f_{0, k}$, writes $f_k = f_{0, k} + (\delta^2 - \delta_m^2) g_k =: f_{\mathrm{full}, k}$. Using $\delta^2 - \delta_m^2 = c_\sigma u_\sigma + c_\varepsilon u_\varepsilon + (h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2$ with $c_\sigma = 2\delta_m h_\sigma$, $c_\varepsilon = -2\delta_m h_\varepsilon$, and $(h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2 = h_\sigma^2 u_\sigma^2 + h_\varepsilon^2 u_\varepsilon^2 - 2 h_\sigma h_\varepsilon u_\sigma u_\varepsilon \in [0, h_\delta^2]$, we have the exact algebraic identity (matching `_odd_parts_bern`)
  $$\begin{aligned}
  P \cdot f &= P_0 f_0 + u_\sigma (P_\sigma f_0 + c_\sigma P_0 g) + u_\varepsilon (P_\varepsilon f_0 + c_\varepsilon P_0 g) \\
  &\quad + u_\sigma^2 (P_{\sigma\sigma} f_{\mathrm{full}} + c_\sigma P_\sigma g + h_\sigma^2 P_0 g) + u_\varepsilon^2 (P_{\varepsilon\varepsilon} f_{\mathrm{full}} + c_\varepsilon P_\varepsilon g + h_\varepsilon^2 P_0 g) \\
  &\quad + u_\sigma u_\varepsilon (P_{\sigma\varepsilon} f_{\mathrm{full}} + c_\varepsilon P_\sigma g + c_\sigma P_\varepsilon g - 2 h_\sigma h_\varepsilon P_0 g) \\
  &\quad + u_\sigma (h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2 P_\sigma g + u_\varepsilon (h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2 P_\varepsilon g + \sum_{p=0}^{3} u_\delta^{3 - p} u_\gamma^p R_{3 - p, p} f_{\mathrm{full}}.
  \end{aligned}$$
  Since $u_\sigma(h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2, u_\varepsilon(h_\sigma u_\sigma - h_\varepsilon u_\varepsilon)^2 \in [-h_\delta^2, h_\delta^2]$ and $u_\delta^{3 - p} u_\gamma^p \in [-1, 1]$ (with $u_\delta$ shared between both channels, so the $p = 0$ terms are combined before `mat_pm1`, while the $p = 1, 2, 3$ terms are enclosed by `mat_pm1` per channel), summing the $(-\delta, \delta)$ and $(-1)^\ell (\delta, \delta)$ parts coefficientwise, enclosing the remainder terms via `mat_u01` and `mat_pm1`, and checking positivity at all four corners $(s_1, s_2) \in \{-1, 1\}^2$ certifies $V^-_{\Delta, \ell}(\alpha) > 0$ at $(u_\sigma, u_\varepsilon)$ by affine convexity (with the frozen real values of $f_{0, k}, g_k$, and the remainders). (Note also that $\delta_m$ is computed from the exact rational $(\Delta_{\sigma, 0}' - \Delta_{\varepsilon, 1}' + \Delta_{\sigma, 1}' - \Delta_{\varepsilon, 0}')/2$, so caching `fk_un` and Casimir jets by the exact pair $(\Delta_{\sigma, 0}' - \Delta_{\varepsilon, 1}', \Delta_{\sigma, 1}' - \Delta_{\varepsilon, 0}')$ is strictly exact.)

- *Identity and isolated $(\sigma, \varepsilon)$ quadratic (mixed):* $I(\alpha)$ is certified by the same second-order Taylor + 4-corner check. For $q(r)$, we multiply by $2\Delta_\sigma - 1 > 0$ to clear the pole of $g_{\Delta_\sigma, 0}^{\pm\delta, \delta}$ at $\Delta_\sigma = 1/2$, writing $\tilde{q} = (2\Delta_\sigma - 1)(q_0, q_1, q_2) = \tilde{q}^{(N)} + \tilde{q}^{\mathrm{tail}}$. The tail $\tilde{q}^{\mathrm{tail}}$ is linear in $f_k - f_k^{(N)}$ and is enclosed directly on $B'$ using Theorem 1(3a) (for $\varepsilon$, multiplied by $2\Delta_\sigma - 1$) and Theorem 1(3d) (for $\sigma$, since $\delta^2 \le 5/4 < 3/2$). For the smooth finite sum $\tilde{q}^{(N)}$, Taylor's theorem along $\gamma(t) = x_m + t v$ ($v = (h_\sigma u_\sigma, h_\varepsilon u_\varepsilon)$) gives
  $$\tilde{q}^{(N)}(x_m + v) = \sum_{p=0}^{3} \frac{1}{p!} \frac{\mathrm{d}^p}{\mathrm{d}t^p}\tilde{q}^{(N)}(x_m + t v)\Big|_{t=0} + \int_0^1 4(1 - t)^3 \cdot \frac{1}{24}\frac{\mathrm{d}^4}{\mathrm{d}t^4}\tilde{q}^{(N)}(x_m + t v)\,\mathrm{d}t.$$
  Since $4(1 - t)^3\,\mathrm{d}t$ is a probability measure on $[0, 1]$ and $v \in [-h_\sigma, h_\sigma] \times [-h_\varepsilon, h_\varepsilon]$, the integral lies in the single fourth-order jet ball `qr4` evaluated at $(B', [-h_\sigma, h_\sigma] \times [-h_\varepsilon, h_\varepsilon])$. The homogeneous degree-$2$ and degree-$3$ terms $H_2(u_\sigma, u_\varepsilon) = c_{20} u_\sigma^2 + c_{11} u_\sigma u_\varepsilon + c_{02} u_\varepsilon^2$ and $H_3(u_\sigma, u_\varepsilon) = c_{30} u_\sigma^3 + c_{21} u_\sigma^2 u_\varepsilon + c_{12} u_\sigma u_\varepsilon^2 + c_{03} u_\varepsilon^3$ are recovered from the four midpoint directions $(1, 0), (0, 1), (1, 1), (1, -1)$ via the exact polarization identities $c_{11} = \frac{1}{2}(H_2(1, 1) - H_2(1, -1))$, $c_{12} = \frac{1}{2}(H_3(1, 1) + H_3(1, -1)) - c_{30}$, and $c_{21} = \frac{1}{2}(H_3(1, 1) - H_3(1, -1)) - c_{03}$ (checked in Stage 1i). On $[r_0, r_1]$, writing $r = (1 - y) r_0 + y r_1$ ($y \in [0, 1]$), $\tilde{q}(r) = (1 - y)^2 b_0 + 2 y(1 - y) b_1 + y^2 b_2$ with the linear Bernstein (blossom) map $b_0 = \tilde{q}_0 + \tilde{q}_1 r_0 + \tilde{q}_2 r_0^2$, $b_1 = \tilde{q}_0 + \tilde{q}_1 \frac{r_0 + r_1}{2} + \tilde{q}_2 r_0 r_1$, $b_2 = \tilde{q}_0 + \tilde{q}_1 r_1 + \tilde{q}_2 r_1^2$. If $b_0 > 0$, $b_2 > 0$, and either $b_1 \ge 0$ or $b_0 b_2 > b_1^2$, then $\tilde{q}(r) > 0$ for all $y \in [0, 1]$ (in the first case because $(1 - y)^2$ and $y^2$ do not vanish simultaneously; in the second because $\tilde{q}(r) = b_0^{-1}[((1 - y) b_0 + y b_1)^2 + y^2 (b_0 b_2 - b_1^2)] > 0$). Because the cone $\{(b_0, b_1, b_2) : (1 - y)^2 b_0 + 2y(1-y) b_1 + y^2 b_2 > 0\;\forall y \in [0, 1]\}$ is convex, applying the linear blossom map to each jet, enclosing the degree-$2, 3, 4$ and tail remainders, and verifying this condition at all four corners $(s_1, s_2) \in \{-1, 1\}^2$ (or, as a fallback in `_check_quad`, applying the same blossom condition after enclosing $\tilde{q}_0, \tilde{q}_1, \tilde{q}_2$ directly) certifies $\tilde{q}(r) > 0$, hence $q(r) > 0$, for all $r \in [r_0, r_1]$ and all $(\Delta_\sigma, \Delta_\varepsilon) \in B'$.

- *Single-correlator OPE isolated check:* In modes `upper` and `lower`, $V_{\Delta_\varepsilon, 0}^{(N)}$ is expanded to first order around the subbox midpoint by the mean value theorem (with derivatives enclosed on the subbox), its radial tail is enclosed on the subbox via Theorem 1(3a) (requiring $\Delta_\varepsilon \ge 1$), and $I_\phi$ is expanded to second order. Checking $I_\phi + M V_{\Delta_\varepsilon, 0} > 0$ and $\pm V_{\Delta_\varepsilon, 0} > 0$ at the 4 corners (or 2 endpoints when `same_ext=True`) certifies both inequalities across the subbox by affine convexity.

Note that the `ball_width` comparisons used to choose between splitting in $s$ or in $B'$ (and the early-abort checks) only affect termination, never soundness. $\square$

### 4.3. Extracting strict OPE bounds and exact stratified coverage

From Lemma 4 and the sum rule (2.1):
- **Single-correlator exclusion:** If $I_\phi(\alpha_1) > 0$, $V_{\Delta, \ell}(\alpha_1) > 0$ on the continuum, and $V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$ (or $\lambda_{\phi\phi\varepsilon} = 0$, or no relevant $\varepsilon$ exists), then $0 = I_\phi(\alpha_1) + \lambda_{\phi\phi\varepsilon}^2 V_{\Delta_\varepsilon, 0}(\alpha_1) + \sum_{\mathrm{cont}} p_{\mathcal{O}} V_{\mathcal{O}} \ge I_\phi(\alpha_1) > 0$, a contradiction.
- **Single-correlator OPE upper/lower bound:** With $V_{\mathcal{O}} > 0$ on the continuum, $I_\phi(\alpha_1) + \lambda_{\phi\phi\varepsilon}^2 V_{\Delta_\varepsilon, 0}(\alpha_1) \le 0$. Subtracting from $I_\phi(\alpha_1) + M V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$ gives $(M - \lambda_{\phi\phi\varepsilon}^2) V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$. Thus $V_{\Delta_\varepsilon, 0}(\alpha_1) > 0$ (`upper`) implies $\lambda_{\phi\phi\varepsilon}^2 < M$, and $V_{\Delta_\varepsilon, 0}(\alpha_1) < 0$ (`lower`) implies $\lambda_{\phi\phi\varepsilon}^2 > M$ (in particular, when $M > 0$, this proves $\lambda_{\phi\phi\varepsilon} \neq 0$ without assuming it a priori).
- **Mixed $r$-interval exclusion:** Under $(A_0)$ and $(H_0)$, suppose $\lambda_{\sigma\sigma\varepsilon} > 0$ and $r = \lambda_{\varepsilon\varepsilon\varepsilon}/\lambda_{\sigma\sigma\varepsilon} \in [r_0, r_1]$. By Lemma 2(2), $p_{\mathcal{O}_-} = 0$ for every $\mathbb{Z}_2$-odd primary with $\ell \ge 1, \Delta = \ell + 1$ (since $\delta \neq 0$). Since $\operatorname{tr}(P_{\mathcal{O}_+} \mathcal{M}_{\Delta, \ell}) \ge 0$ for $P_{\mathcal{O}_+} \succeq 0$ and $\mathcal{M}_{\Delta, \ell} \succ 0$, and $p_{\mathcal{O}_-} V^-_{\Delta, \ell} \ge 0$ and $\lambda_{\sigma\sigma\varepsilon}^2 q(r) > 0$, (2.1) yields $0 \ge I(\alpha) > 0$, a contradiction. Hence $r \notin [r_0, r_1]$.
- **Exact stratified coverage (Stage 4 of `verify.py`):** Given a closed target rectangle $R = [S_0, S_1] \times [E_0, E_1]$ and finitely many closed axis-aligned rational tiles, let $S_0 = x_0 < x_1 < \dots < x_K = S_1$ and $E_0 = y_0 < y_1 < \dots < y_M = E_1$ be the sorted sets of all tile endpoints falling in $[S_0, S_1]$ and $[E_0, E_1]$, together with $S_0, S_1$ and $E_0, E_1$ (and, in the N2 check, the four boundary coordinates of $R_{6652}^\circ$). Partition $[S_0, S_1]$ into the $2K + 1$ strata $\{x_i\}$ and $(x_i, x_{i+1})$ (represented by $x_i$ and $(x_i + x_{i+1})/2$), and similarly $[E_0, E_1]$ into $2M + 1$ strata (omitting $\{y_0\}$ for the half-open interval $(1/2, 3]$ in the N2 check). Because every tile is a closed rectangle whose endpoints lie in $\{x_i\}$ and $\{y_j\}$ (or outside $R$), membership of a point in any tile is constant on each product stratum (every 2D open cell, 1D open edge, and 0D vertex). Hence checking the exact rational representative of every stratum certifies coverage of *every* real point of $R$ with zero boundary gaps.

  At each stratum $(x, y)$ of $R$, Stage 4 verifies in exact `Fraction` arithmetic that either (a) $(x, y)$ lies in an `ssss_excl` tile, or (b) $(x, y)$ lies in an `eeee` tile ($\lambda_{\varepsilon\varepsilon\varepsilon}^2 < U$) and an `ssss_sse` (or `bench_sse`) lower tile ($\lambda_{\sigma\sigma\varepsilon}^2 > p_{\mathrm{lo}} > 0$) with $U \le R_{\mathrm{cap}}^2 p_{\mathrm{lo}}$ ($R_{\mathrm{cap}} \in \{20, 25\}$), which forces $\lambda_{\sigma\sigma\varepsilon} \neq 0$ (hence $\lambda_{\sigma\sigma\varepsilon} > 0$ after fixing the sign of $\varepsilon$) and $r^2 = \lambda_{\varepsilon\varepsilon\varepsilon}^2 / \lambda_{\sigma\sigma\varepsilon}^2 < U / p_{\mathrm{lo}} \le R_{\mathrm{cap}}^2$, i.e., $r \in (-R_{\mathrm{cap}}, R_{\mathrm{cap}}) \subset [-R_{\mathrm{cap}}, R_{\mathrm{cap}}]$. Merging all closed mixed exclusion intervals $[r_0, r_1]$ of tiles containing $(x, y)$, either one merged interval covers $[-R_{\mathrm{cap}}, R_{\mathrm{cap}}]$ (excluding $(x, y)$ completely), or the merged intervals cover $[-R_{\mathrm{cap}}, r_{\mathrm{lo}}] \cup [r_{\mathrm{hi}}, R_{\mathrm{cap}}]$ with $0 < r_{\mathrm{lo}} < r_{\mathrm{hi}}$, forcing $r \in (r_{\mathrm{lo}}, r_{\mathrm{hi}})$. Together with an `ssss_sse` (or `bench_sse`) upper tile $\lambda_{\sigma\sigma\varepsilon}^2 < p_{\mathrm{hi}}$, since $r > r_{\mathrm{lo}} > 0$ and $\lambda_{\sigma\sigma\varepsilon} > 0$, we obtain $\lambda_{\varepsilon\varepsilon\varepsilon} = r \lambda_{\sigma\sigma\varepsilon} > 0$ and
  $$r_{\mathrm{lo}}^2\, p_{\mathrm{lo}} < \lambda_{\varepsilon\varepsilon\varepsilon}^2 < r_{\mathrm{hi}}^2\, p_{\mathrm{hi}}.$$
  Finally, every outward-rounded decimal bound $(d_-, d_+)$ for a strictly positive quantity with certified square in $(Q_-, Q_+)$ is verified by exact rational squaring $d_-^2 \le Q_-$ and $d_+^2 \ge Q_+$, preserving the strict open interval $(d_-, d_+)$.

---

## 5. Certified Theorems and Complete Tile Inventory

All integer functionals are stored in `certificates.json` (170631 bytes, SHA-256 `4a7c734cee228e76488aec942062b96f35189e5a75a9704f197d876ab21c2d2a`, 225 tiles total, 68875 certified leaves total, zero floating-point tokens). Each functional is certified by `verify.py` (Stage 3) at working parameters $(\Lambda, \text{prec}, N) \in \{(7, 180, 36), (9, 200, 44), (11, 260, 52), (13, 280, 56)\}$, with exact `Fraction` stratified coverage verified in Stage 4.

### 5.1. Coarse $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ upper bound and N2 localization

**Proposition 1 (Single-correlator upper bound on $\lambda_{\varepsilon\varepsilon\varepsilon}^2$).** *Assume $(A_0)$ and $(H_\varepsilon)$ (no spin-$2$ gap). Then:*
- *for every $\Delta_\varepsilon \in [123/100, 3/2] = [1.23, 1.50]$, $\lambda_{\varepsilon\varepsilon\varepsilon}^2 < 400$ (hence $\lvert\lambda_{\varepsilon\varepsilon\varepsilon}\rvert < 20$);*
- *for every $\Delta_\varepsilon \in [3/2, 31/20] = [1.50, 1.55]$, $\lambda_{\varepsilon\varepsilon\varepsilon}^2 < 625$ (hence $\lvert\lambda_{\varepsilon\varepsilon\varepsilon}\rvert < 25$).*

*Proof.* Stage 3 certifies all 8 $\Lambda = 11$, $\ell_* = 16$ tiles in `eeee` (`mode="upper"`, `same_ext=True`, `spin2_gap=None`, `scalar_gap=3`; 1695 leaves total). Stage 4 verifies that the tiles with $M = 400$ cover all 11 strata of $[123/100, 3/2]$ and the tiles with $M \le 625$ cover all 7 strata of $[3/2, 31/20]$. Applying Lemma 1, Lemma 4, and the single-correlator upper-bound deduction of §4.3 to $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ yields the stated strict bounds. $\square$

**Proposition 2 (Independent re-certification of the N2 localization [14, Theorem 1(i)–(ii)]).** *Assume $(A_0)$ and $(H_1)$, and suppose $\Delta_\sigma \in [1001/2000, 11/10] = [0.5005, 1.1]$. Then $\mathcal{T}$ contains a unique non-identity parity-even $\mathbb{Z}_2$-even scalar primary $\varepsilon$ with $\Delta_\varepsilon < 3$, it satisfies $\lambda_{\sigma\sigma\varepsilon} \neq 0$, and*
$$(\Delta_\sigma, \Delta_\varepsilon) \in R_{6652}^\circ := \left(\frac{1019}{2000},\, \frac{263}{500}\right) \times \left(\frac{63}{50},\, \frac{37}{25}\right) = (0.5095,\, 0.526) \times (1.26,\, 1.48).$$

*Proof.* The 61 exact integer functionals in `n2_6652` (42 at $\Lambda = 9$, 19 at $\Lambda = 11$, all $\ell_* = 16$) are obtained by converting the 61 functionals of #6652 [14] from the $\partial_z^m \partial_{\bar{z}}^n$ basis to the $[a^p b^{2q}]$ basis (via $z - 1/2 = (a+b)/2$, $\bar{z} - 1/2 = (a-b)/2$, dividing out the greatest common divisor) and are treated as untrusted witnesses. Stage 3 certifies all 61 tiles in `mode="exclude"` with `spin2_gap = 11/2` and `scalar_gap = 3` (5921 leaves total). Stage 4 verifies that: (i) every one of the 37 strata of $[1001/2000, 11/10]$ is covered by a tile with upper endpoint $\Delta_1 = 3$ (which in particular has $I_\sigma(\alpha_1) > 0$ and $V_{\Delta, \ell}(\alpha_1) > 0$ on all $\mathbb{Z}_2$-even scalars with $\Delta \ge 3$ and all allowed $\ell \ge 2$ primaries); and (ii) every one of the 1621 strata of $([1001/2000, 11/10] \times (1/2, 3]) \setminus R_{6652}^\circ$ (including the entire boundary $\partial R_{6652}$) is covered by at least one tile. By (i) and §4.3, $\sigma \times \sigma$ must contain a non-identity parity-even $\mathbb{Z}_2$-even scalar primary $\varepsilon$ with $\Delta_\varepsilon \in [1/2, 3)$ and $\lambda_{\sigma\sigma\varepsilon} \neq 0$; by $(H_1)$ it is unique (multiplicity $1$). By Lemma 2(1), $\Delta_\varepsilon = 1/2$ would imply $\lambda_{\sigma\sigma\varepsilon} = 0$, a contradiction; hence $\Delta_\varepsilon \in (1/2, 3)$. By (ii) and Lemma 4, every $(\Delta_\sigma, \Delta_\varepsilon) \notin R_{6652}^\circ$ is excluded. $\square$

### 5.2. Main OPE-coefficient theorems

**Theorem 2 (Certified two-sided OPE bounds without a spin-$2$ gap).** *Assume $(A_0)$ and $(H_0)$ (no spin-$2$ gap, no stress tensor, no Ward identity). Whenever $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{Reeh}}$, we have $\lambda_{\sigma\sigma\varepsilon} \neq 0$; choosing the sign of $\varepsilon$ so that $\lambda_{\sigma\sigma\varepsilon} > 0$ and writing $r = \lambda_{\varepsilon\varepsilon\varepsilon}/\lambda_{\sigma\sigma\varepsilon}$ (note $R_{6652} \subset R_{\mathrm{Reeh}}$):*
- *(a) For every $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{Reeh}} = [1011/2000, 27/50] \times [123/100, 31/20]$,*
  $$\lambda_{\sigma\sigma\varepsilon}^2 \in \left(26/25,\, 57/50\right), \qquad r \in \left(13/10,\, 33/20\right), \qquad \lambda_{\varepsilon\varepsilon\varepsilon}^2 \in \left(2197/1250,\, 123057/40000\right),$$
  *and in particular $\lambda_{\sigma\sigma\varepsilon} \in (1.019803902718,\, 1.067707825204)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} \in (1.325745073534,\, 1.753974059102)$.*
- *(b) For every $(\Delta_\sigma, \Delta_\varepsilon) \in R_{6652} = [1019/2000, 263/500] \times [63/50, 37/25]$,*
  $$\lambda_{\sigma\sigma\varepsilon}^2 \in \left(107/100,\, 57/50\right), \qquad r \in \left(27/20,\, 8/5\right), \qquad \lambda_{\varepsilon\varepsilon\varepsilon}^2 \in \left(78003/40000,\, 1824/625\right),$$
  *and in particular $\lambda_{\sigma\sigma\varepsilon} \in (1.034408043278,\, 1.067707825204)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} \in (1.396450858426,\, 1.708332520326)$.*

*Proof.* Note that $(H_0)$ implies $(H_\varepsilon)$, so Proposition 1 holds on $[123/100, 31/20]$. On $R_{\mathrm{Reeh}}$, $1/2 < 1011/2000 \le \Delta_\sigma \le 27/50 < 1 < 123/100 \le \Delta_\varepsilon \le 31/20$ and $\delta^2 \le 4363921/4000000 < 5/4$. Stage 3 certifies (all with `spin2_gap=None` and `scalar_gap=3`): 14 single-correlator exclusion tiles in `ssss_excl` (1220 leaves), 29 single-correlator OPE tiles in `ssss_sse` (19 lower, 10 upper; 7958 leaves), and 109 mixed $(\sigma, \varepsilon)$ $r$-exclusion tiles in `mixed_reeh` (64 at $\Lambda = 7$, 45 at $\Lambda = 9$; 51081 leaves). By Lemma 1, Lemma 2(2), Theorem 1, Lemma 3, Lemma 4, and the exact stratified-coverage argument of §4.3:
- For $R_{\mathrm{Reeh}}$, Stage 4 inspects all 2345 strata: 987 are excluded by `ssss_excl`, 1116 are excluded by `mixed_reeh` covering $[-R_{\mathrm{cap}}, R_{\mathrm{cap}}]$, and on every one of the 242 surviving strata we have $p_{\mathrm{lo}} \ge 26/25 > 0$, $p_{\mathrm{hi}} \le 57/50$, $r_{\mathrm{lo}} \ge 13/10 > 0$, $r_{\mathrm{hi}} \le 33/20$, $r_{\mathrm{lo}}^2 p_{\mathrm{lo}} \ge 2197/1250$, and $r_{\mathrm{hi}}^2 p_{\mathrm{hi}} \le 123057/40000$.
- For $R_{6652}$, Stage 4 inspects all 987 strata: 331 are excluded by `ssss_excl`, 556 are excluded by `mixed_reeh`, and on every one of the 100 surviving strata we have $p_{\mathrm{lo}} \ge 107/100 > 0$, $p_{\mathrm{hi}} \le 57/50$, $r_{\mathrm{lo}} \ge 27/20 > 0$, $r_{\mathrm{hi}} \le 8/5$, $r_{\mathrm{lo}}^2 p_{\mathrm{lo}} \ge 78003/40000$, and $r_{\mathrm{hi}}^2 p_{\mathrm{hi}} \le 1824/625$.

(Notice that $\lambda_{\varepsilon\varepsilon\varepsilon}^2$ is bounded stratum-by-stratum via $r_{\mathrm{lo}}^2 p_{\mathrm{lo}}$ and $r_{\mathrm{hi}}^2 p_{\mathrm{hi}}$, which can be strictly tighter than multiplying the global extrema of $r$ and $\lambda_{\sigma\sigma\varepsilon}^2$.) In both cases, every non-excluded point satisfies $\lambda_{\sigma\sigma\varepsilon}^2 > p_{\mathrm{lo}} > 0$ (proving $\lambda_{\sigma\sigma\varepsilon} \neq 0$), and after fixing $\lambda_{\sigma\sigma\varepsilon} > 0$, $r > r_{\mathrm{lo}} > 0$ forces $\lambda_{\varepsilon\varepsilon\varepsilon} = r \lambda_{\sigma\sigma\varepsilon} > 0$. Exact rational squaring in Stage 4 verifies the four 12-digit outward-rounded decimal bounds in each part. $\square$

**Theorem 3 (Self-contained certified OPE bounds under N1/N2 assumptions).** *Assume $(A_0)$ and $(H_1)$, and suppose $\Delta_\sigma \in [1001/2000, 11/10] = [0.5005, 1.1]$. Then $\mathcal{T}$ contains a unique non-identity parity-even $\mathbb{Z}_2$-even scalar primary $\varepsilon$ with $\Delta_\varepsilon < 3$, satisfying $(\Delta_\sigma, \Delta_\varepsilon) \in R_{6652}^\circ$ and $\lambda_{\sigma\sigma\varepsilon} \neq 0$; fixing the sign of $\varepsilon$ so that $\lambda_{\sigma\sigma\varepsilon} > 0$,*
$$\lambda_{\sigma\sigma\varepsilon}^2 \in \left(107/100,\, 57/50\right), \qquad r \in \left(27/20,\, 8/5\right), \qquad \lambda_{\varepsilon\varepsilon\varepsilon}^2 \in \left(78003/40000,\, 1824/625\right),$$
*and hence $\lambda_{\sigma\sigma\varepsilon} \in (1.034408043278,\, 1.067707825204)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} \in (1.396450858426,\, 1.708332520326)$.*

*Proof.* Proposition 2 yields the existence and uniqueness (multiplicity $1$) of $\varepsilon$, $\lambda_{\sigma\sigma\varepsilon} \neq 0$, and $(\Delta_\sigma, \Delta_\varepsilon) \in R_{6652}^\circ \subset R_{6652}$. Together with the uniqueness of $\sigma$ in $(H_1)$, this establishes $(H_0)$. Applying Theorem 2(b) completes the proof. $\square$

**Theorem 4 (Conditional certified OPE bounds on the benchmark box $R_{\mathrm{bench}}$).** *Assume $(A_0)$ and $(H_0)$ (no spin-$2$ gap, no stress tensor, no Ward identity), and assume independently that $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{bench}} = [259/500, 5183/10000] \times [353/250, 14133/10000] = [0.5180, 0.5183] \times [1.4120, 1.4133]$. Then $\lambda_{\sigma\sigma\varepsilon} \neq 0$, and with $\lambda_{\sigma\sigma\varepsilon} > 0$,*
$$\lambda_{\sigma\sigma\varepsilon}^2 \in \left(221/200,\, 277/250\right), \qquad r \in \left(71/50,\, 37/25\right), \qquad \lambda_{\varepsilon\varepsilon\varepsilon}^2 \in \left(1114061/500000,\, 379213/156250\right),$$
*and hence $\lambda_{\sigma\sigma\varepsilon} \in (1.051189802081,\, 1.052615789356)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} \in (1.492689518955,\, 1.557871368246)$.*

*Proof.* Stage 3 certifies (with `spin2_gap=None`, `scalar_gap=3`) the 2 $\Lambda = 13$, $\ell_* = 18$ single-correlator tiles in `bench_sse` (522 leaves) and the 2 $\Lambda = 9$, $\ell_* = 14$ mixed tiles in `bench_mixed` (478 leaves). Since $[353/250, 14133/10000] \subset [123/100, 3/2]$, Proposition 1 gives $\lambda_{\varepsilon\varepsilon\varepsilon}^2 < 400$, and `bs_01` gives $\lambda_{\sigma\sigma\varepsilon}^2 > 221/200 > 1$ (while `bs_02` gives $\lambda_{\sigma\sigma\varepsilon}^2 < 277/250$), so $\lvert r \rvert < 20$. Stage 4 verifies all 9 strata of $R_{\mathrm{bench}}$ (9 surviving, 0 single-excluded, 0 mixed-excluded), yielding $r \in (71/50, 37/25)$, $\lambda_{\varepsilon\varepsilon\varepsilon}^2 \in (1114061/500000, 379213/156250)$, and the outward-rounded decimal bounds by exact rational squaring. $\square$

### 5.3. Complete certificate tile inventory

Summary by section (exact integer vectors $\alpha$ are stored verbatim in `certificates.json`):

| Section | Spin-$2$ gap | Tiles | $\Lambda$ | Certified leaves |
| --- | --- | --- | --- | --- |
| `eeee` | None | 8 | 11 | 1695 |
| `ssss_excl` | None | 14 | 11 | 1220 |
| `ssss_sse` | None | 29 | 11 | 7958 |
| `mixed_reeh` | None | 109 | 7 (64), 9 (45) | 51081 |
| `bench_sse` | None | 2 | 13 | 522 |
| `bench_mixed` | None | 2 | 9 | 478 |
| `n2_6652` (from [14]) | $\Delta \in \{3\} \cup [11/2, \infty)$ | 61 | 9 (42), 11 (19) | 5921 |
| **Total** | — | **225** | — | **68875** |

#### Single-correlator tiles (`eeee`, `ssss_excl`, `ssss_sse`, `bench_sse`)

| ID | $\Lambda$ | $\ell_*$ | $\Delta_\phi$ interval | $\Delta_\varepsilon$ interval | Mode / bound | Leaves |
| --- | --- | --- | --- | --- | --- | --- |
| `ee_01` | 11 | 16 | `[123/100, 131/100]` | $= \Delta_\phi$ | upper `400` | 269 |
| `ee_02` | 11 | 16 | `[131/100, 69/50]` | $= \Delta_\phi$ | upper `400` | 240 |
| `ee_03` | 11 | 16 | `[69/50, 36/25]` | $= \Delta_\phi$ | upper `400` | 261 |
| `ee_04` | 11 | 16 | `[36/25, 37/25]` | $= \Delta_\phi$ | upper `400` | 253 |
| `ee_05` | 11 | 16 | `[37/25, 3/2]` | $= \Delta_\phi$ | upper `400` | 151 |
| `ee_06` | 11 | 16 | `[3/2, 61/40]` | $= \Delta_\phi$ | upper `625` | 214 |
| `ee_07` | 11 | 16 | `[61/40, 77/50]` | $= \Delta_\phi$ | upper `625` | 159 |
| `ee_08` | 11 | 16 | `[77/50, 31/20]` | $= \Delta_\phi$ | upper `625` | 148 |
| `ex_01` | 11 | 16 | `[1011/2000, 127/250]` | `[123/100, 31/20]` | exclude | 108 |
| `ex_02` | 11 | 16 | `[127/250, 511/1000]` | `[133/100, 31/20]` | exclude | 104 |
| `ex_03` | 11 | 16 | `[127/250, 511/1000]` | `[123/100, 5/4]` | exclude | 109 |
| `ex_04` | 11 | 16 | `[511/1000, 257/500]` | `[69/50, 31/20]` | exclude | 116 |
| `ex_05` | 11 | 16 | `[257/500, 517/1000]` | `[71/50, 31/20]` | exclude | 67 |
| `ex_06` | 11 | 16 | `[517/1000, 13/25]` | `[36/25, 31/20]` | exclude | 66 |
| `ex_07` | 11 | 16 | `[13/25, 523/1000]` | `[73/50, 31/20]` | exclude | 61 |
| `ex_08` | 11 | 16 | `[523/1000, 263/500]` | `[147/100, 31/20]` | exclude | 76 |
| `ex_09` | 11 | 16 | `[263/500, 53/100]` | `[149/100, 31/20]` | exclude | 74 |
| `ex_10` | 11 | 16 | `[53/100, 107/200]` | `[151/100, 31/20]` | exclude | 100 |
| `ex_11` | 11 | 16 | `[107/200, 27/50]` | `[153/100, 31/20]` | exclude | 101 |
| `ex_12` | 11 | 16 | `[517/1000, 519/1000]` | `[143/100, 36/25]` | exclude | 79 |
| `ex_13` | 11 | 16 | `[519/1000, 1039/2000]` | `[143/100, 36/25]` | exclude | 79 |
| `ex_14` | 11 | 16 | `[107/200, 43/80]` | `[38/25, 153/100]` | exclude | 80 |
| `ss_01` | 11 | 16 | `[127/250, 511/1000]` | `[5/4, 133/100]` | lower `1` | 68 |
| `ss_02` | 11 | 16 | `[511/1000, 257/500]` | `[123/100, 69/50]` | lower `1` | 96 |
| `ss_03` | 11 | 16 | `[257/500, 517/1000]` | `[123/100, 71/50]` | lower `1` | 109 |
| `ss_04` | 11 | 16 | `[517/1000, 13/25]` | `[123/100, 36/25]` | lower `1` | 135 |
| `ss_05` | 11 | 16 | `[13/25, 523/1000]` | `[123/100, 73/50]` | lower `1` | 156 |
| `ss_06` | 11 | 16 | `[523/1000, 263/500]` | `[123/100, 147/100]` | lower `1` | 164 |
| `ss_07` | 11 | 16 | `[263/500, 53/100]` | `[123/100, 149/100]` | lower `1` | 317 |
| `ss_08` | 11 | 16 | `[53/100, 107/200]` | `[123/100, 151/100]` | lower `1` | 330 |
| `ss_09` | 11 | 16 | `[107/200, 27/50]` | `[123/100, 153/100]` | lower `1` | 344 |
| `ss_10` | 11 | 16 | `[129/250, 517/1000]` | `[553/400, 71/50]` | lower `11/10` | 1250 |
| `ss_11` | 11 | 16 | `[129/250, 517/1000]` | `[553/400, 71/50]` | upper `57/50` | 227 |
| `ss_12` | 11 | 16 | `[517/1000, 519/1000]` | `[139/100, 143/100]` | lower `109/100` | 419 |
| `ss_13` | 11 | 16 | `[517/1000, 519/1000]` | `[139/100, 143/100]` | upper `57/50` | 165 |
| `ss_14` | 11 | 16 | `[519/1000, 1039/2000]` | `[7/5, 143/100]` | lower `109/100` | 82 |
| `ss_15` | 11 | 16 | `[519/1000, 1039/2000]` | `[7/5, 143/100]` | upper `113/100` | 88 |
| `ss_16` | 11 | 16 | `[1039/2000, 13/25]` | `[141/100, 36/25]` | lower `109/100` | 737 |
| `ss_17` | 11 | 16 | `[1039/2000, 13/25]` | `[141/100, 36/25]` | upper `28/25` | 104 |
| `ss_18` | 11 | 16 | `[13/25, 523/1000]` | `[141/100, 73/50]` | lower `107/100` | 352 |
| `ss_19` | 11 | 16 | `[13/25, 523/1000]` | `[141/100, 73/50]` | upper `57/50` | 111 |
| `ss_20` | 11 | 16 | `[523/1000, 263/500]` | `[143/100, 147/100]` | lower `107/100` | 876 |
| `ss_21` | 11 | 16 | `[523/1000, 263/500]` | `[143/100, 147/100]` | upper `28/25` | 251 |
| `ss_22` | 11 | 16 | `[263/500, 53/100]` | `[36/25, 149/100]` | lower `21/20` | 174 |
| `ss_23` | 11 | 16 | `[263/500, 53/100]` | `[36/25, 149/100]` | upper `113/100` | 131 |
| `ss_24` | 11 | 16 | `[53/100, 107/200]` | `[73/50, 151/100]` | lower `26/25` | 345 |
| `ss_25` | 11 | 16 | `[53/100, 107/200]` | `[73/50, 151/100]` | upper `113/100` | 174 |
| `ss_26` | 11 | 16 | `[107/200, 43/80]` | `[293/200, 38/25]` | lower `21/20` | 305 |
| `ss_27` | 11 | 16 | `[107/200, 43/80]` | `[293/200, 38/25]` | upper `113/100` | 132 |
| `ss_28` | 11 | 16 | `[43/80, 27/50]` | `[37/25, 153/100]` | lower `26/25` | 195 |
| `ss_29` | 11 | 16 | `[43/80, 27/50]` | `[37/25, 153/100]` | upper `113/100` | 121 |
| `bs_01` | 13 | 18 | `[259/500, 5183/10000]` | `[353/250, 14133/10000]` | lower `221/200` | 287 |
| `bs_02` | 13 | 18 | `[259/500, 5183/10000]` | `[353/250, 14133/10000]` | upper `277/250` | 235 |

#### Mixed-correlator tiles (`mixed_reeh`, `bench_mixed`)

| ID | $\Lambda$ | $\ell_*$ | $\Delta_\sigma$ interval | $\Delta_\varepsilon$ interval | Excluded $r$ interval | Leaves |
| --- | --- | --- | --- | --- | --- | --- |
| `mx_001` | 7 | 12 | `[127/250, 511/1000]` | `[5/4, 133/100]` | `[-20, 5/4]` | 290 |
| `mx_002` | 7 | 12 | `[127/250, 511/1000]` | `[5/4, 133/100]` | `[5/4, 7/4]` | 391 |
| `mx_003` | 7 | 12 | `[127/250, 511/1000]` | `[5/4, 133/100]` | `[7/4, 20]` | 153 |
| `mx_004` | 7 | 12 | `[511/1000, 257/500]` | `[123/100, 131/100]` | `[-20, 5/4]` | 322 |
| `mx_005` | 7 | 12 | `[511/1000, 257/500]` | `[123/100, 131/100]` | `[5/4, 7/4]` | 389 |
| `mx_006` | 7 | 12 | `[511/1000, 257/500]` | `[123/100, 131/100]` | `[7/4, 20]` | 145 |
| `mx_007` | 7 | 12 | `[511/1000, 257/500]` | `[131/100, 69/50]` | `[-20, 5/4]` | 334 |
| `mx_008` | 7 | 12 | `[511/1000, 257/500]` | `[131/100, 69/50]` | `[7/4, 20]` | 174 |
| `mx_009` | 7 | 12 | `[257/500, 517/1000]` | `[123/100, 33/25]` | `[-20, 5/4]` | 251 |
| `mx_010` | 7 | 12 | `[257/500, 517/1000]` | `[123/100, 33/25]` | `[5/4, 7/4]` | 230 |
| `mx_011` | 7 | 12 | `[257/500, 517/1000]` | `[123/100, 33/25]` | `[7/4, 20]` | 151 |
| `mx_012` | 7 | 12 | `[257/500, 517/1000]` | `[33/25, 67/50]` | `[5/4, 7/4]` | 163 |
| `mx_013` | 7 | 12 | `[257/500, 517/1000]` | `[33/25, 34/25]` | `[-20, 5/4]` | 256 |
| `mx_014` | 7 | 12 | `[257/500, 517/1000]` | `[33/25, 34/25]` | `[7/4, 20]` | 130 |
| `mx_015` | 7 | 12 | `[257/500, 517/1000]` | `[34/25, 71/50]` | `[-20, 5/4]` | 279 |
| `mx_016` | 7 | 12 | `[257/500, 517/1000]` | `[34/25, 71/50]` | `[7/4, 20]` | 183 |
| `mx_017` | 7 | 12 | `[129/250, 517/1000]` | `[553/400, 139/100]` | `[3/2, 7/4]` | 144 |
| `mx_018` | 7 | 12 | `[129/250, 517/1000]` | `[139/100, 71/50]` | `[8/5, 7/4]` | 251 |
| `mx_019` | 7 | 12 | `[129/250, 517/1000]` | `[1121/800, 71/50]` | `[5/4, 27/20]` | 206 |
| `mx_020` | 7 | 12 | `[517/1000, 519/1000]` | `[141/100, 143/100]` | `[5/4, 27/20]` | 275 |
| `mx_021` | 7 | 12 | `[517/1000, 13/25]` | `[27/20, 137/100]` | `[5/4, 7/4]` | 193 |
| `mx_022` | 7 | 12 | `[517/1000, 13/25]` | `[27/20, 139/100]` | `[-20, 5/4]` | 298 |
| `mx_023` | 7 | 12 | `[517/1000, 13/25]` | `[27/20, 139/100]` | `[7/4, 20]` | 136 |
| `mx_024` | 7 | 12 | `[517/1000, 13/25]` | `[139/100, 36/25]` | `[-20, 5/4]` | 347 |
| `mx_025` | 7 | 12 | `[517/1000, 13/25]` | `[139/100, 36/25]` | `[7/4, 20]` | 210 |
| `mx_026` | 7 | 12 | `[517/1000, 263/500]` | `[123/100, 13/10]` | `[-20, 5/4]` | 188 |
| `mx_027` | 7 | 12 | `[517/1000, 263/500]` | `[123/100, 13/10]` | `[5/4, 7/4]` | 164 |
| `mx_028` | 7 | 12 | `[517/1000, 263/500]` | `[123/100, 13/10]` | `[7/4, 20]` | 131 |
| `mx_029` | 7 | 12 | `[517/1000, 263/500]` | `[13/10, 27/20]` | `[-20, 5/4]` | 282 |
| `mx_030` | 7 | 12 | `[517/1000, 263/500]` | `[13/10, 27/20]` | `[5/4, 7/4]` | 242 |
| `mx_031` | 7 | 12 | `[517/1000, 263/500]` | `[13/10, 27/20]` | `[7/4, 20]` | 140 |
| `mx_032` | 7 | 12 | `[519/1000, 1039/2000]` | `[7/5, 141/100]` | `[3/2, 7/4]` | 182 |
| `mx_033` | 7 | 12 | `[13/25, 523/1000]` | `[27/20, 69/50]` | `[5/4, 7/4]` | 214 |
| `mx_034` | 7 | 12 | `[13/25, 523/1000]` | `[27/20, 141/100]` | `[-20, 5/4]` | 362 |
| `mx_035` | 7 | 12 | `[13/25, 523/1000]` | `[27/20, 141/100]` | `[7/4, 20]` | 156 |
| `mx_036` | 7 | 12 | `[13/25, 523/1000]` | `[141/100, 73/50]` | `[-20, 5/4]` | 305 |
| `mx_037` | 7 | 12 | `[13/25, 523/1000]` | `[141/100, 73/50]` | `[7/4, 20]` | 300 |
| `mx_038` | 7 | 12 | `[523/1000, 263/500]` | `[27/20, 71/50]` | `[7/4, 20]` | 183 |
| `mx_039` | 7 | 12 | `[523/1000, 263/500]` | `[71/50, 147/100]` | `[-20, 5/4]` | 359 |
| `mx_040` | 7 | 12 | `[523/1000, 263/500]` | `[71/50, 147/100]` | `[7/4, 20]` | 298 |
| `mx_041` | 7 | 12 | `[263/500, 53/100]` | `[7/5, 36/25]` | `[-20, 5/4]` | 359 |
| `mx_042` | 7 | 12 | `[263/500, 53/100]` | `[7/5, 36/25]` | `[7/4, 20]` | 206 |
| `mx_043` | 7 | 12 | `[263/500, 53/100]` | `[36/25, 149/100]` | `[-20, 5/4]` | 262 |
| `mx_044` | 7 | 12 | `[263/500, 53/100]` | `[36/25, 149/100]` | `[7/4, 20]` | 364 |
| `mx_045` | 7 | 12 | `[263/500, 533/1000]` | `[123/100, 33/25]` | `[-20, 5/4]` | 210 |
| `mx_046` | 7 | 12 | `[263/500, 533/1000]` | `[123/100, 33/25]` | `[5/4, 7/4]` | 169 |
| `mx_047` | 7 | 12 | `[263/500, 533/1000]` | `[123/100, 33/25]` | `[7/4, 20]` | 152 |
| `mx_048` | 7 | 12 | `[263/500, 533/1000]` | `[33/25, 7/5]` | `[-20, 5/4]` | 454 |
| `mx_049` | 7 | 12 | `[263/500, 533/1000]` | `[33/25, 7/5]` | `[5/4, 7/4]` | 462 |
| `mx_050` | 7 | 12 | `[263/500, 533/1000]` | `[33/25, 7/5]` | `[7/4, 20]` | 187 |
| `mx_051` | 7 | 12 | `[53/100, 107/200]` | `[7/5, 143/100]` | `[5/4, 7/4]` | 295 |
| `mx_052` | 7 | 12 | `[53/100, 107/200]` | `[7/5, 73/50]` | `[7/4, 20]` | 247 |
| `mx_053` | 7 | 12 | `[53/100, 107/200]` | `[73/50, 151/100]` | `[-25, 5/4]` | 282 |
| `mx_054` | 7 | 12 | `[53/100, 107/200]` | `[73/50, 151/100]` | `[7/4, 25]` | 416 |
| `mx_055` | 7 | 12 | `[533/1000, 27/50]` | `[123/100, 33/25]` | `[-20, 5/4]` | 204 |
| `mx_056` | 7 | 12 | `[533/1000, 27/50]` | `[123/100, 33/25]` | `[5/4, 7/4]` | 163 |
| `mx_057` | 7 | 12 | `[533/1000, 27/50]` | `[123/100, 33/25]` | `[7/4, 20]` | 149 |
| `mx_058` | 7 | 12 | `[533/1000, 27/50]` | `[33/25, 7/5]` | `[-20, 5/4]` | 393 |
| `mx_059` | 7 | 12 | `[533/1000, 27/50]` | `[33/25, 7/5]` | `[5/4, 7/4]` | 272 |
| `mx_060` | 7 | 12 | `[533/1000, 27/50]` | `[33/25, 7/5]` | `[7/4, 20]` | 197 |
| `mx_061` | 7 | 12 | `[107/200, 27/50]` | `[7/5, 29/20]` | `[7/4, 20]` | 192 |
| `mx_062` | 7 | 12 | `[107/200, 27/50]` | `[29/20, 37/25]` | `[7/4, 20]` | 226 |
| `mx_063` | 7 | 12 | `[107/200, 27/50]` | `[37/25, 153/100]` | `[-25, 5/4]` | 260 |
| `mx_064` | 7 | 12 | `[43/80, 27/50]` | `[301/200, 153/100]` | `[5/4, 13/10]` | 212 |
| `mx_065` | 9 | 14 | `[511/1000, 257/500]` | `[131/100, 69/50]` | `[5/4, 7/4]` | 979 |
| `mx_066` | 9 | 14 | `[257/500, 129/250]` | `[34/25, 11/8]` | `[5/4, 7/4]` | 678 |
| `mx_067` | 9 | 14 | `[257/500, 129/250]` | `[11/8, 139/100]` | `[5/4, 7/4]` | 1259 |
| `mx_068` | 9 | 14 | `[257/500, 129/250]` | `[139/100, 71/50]` | `[5/4, 7/4]` | 674 |
| `mx_069` | 9 | 14 | `[257/500, 517/1000]` | `[67/50, 34/25]` | `[5/4, 7/4]` | 486 |
| `mx_070` | 9 | 14 | `[129/250, 517/1000]` | `[34/25, 11/8]` | `[5/4, 7/4]` | 346 |
| `mx_071` | 9 | 14 | `[129/250, 517/1000]` | `[11/8, 553/400]` | `[5/4, 7/4]` | 441 |
| `mx_072` | 9 | 14 | `[129/250, 517/1000]` | `[553/400, 1121/800]` | `[5/4, 27/20]` | 792 |
| `mx_073` | 9 | 14 | `[517/1000, 519/1000]` | `[139/100, 141/100]` | `[5/4, 27/20]` | 869 |
| `mx_074` | 9 | 14 | `[517/1000, 519/1000]` | `[139/100, 143/100]` | `[8/5, 7/4]` | 326 |
| `mx_075` | 9 | 14 | `[517/1000, 13/25]` | `[137/100, 139/100]` | `[5/4, 7/4]` | 1529 |
| `mx_076` | 9 | 14 | `[519/1000, 1039/2000]` | `[7/5, 141/100]` | `[5/4, 27/20]` | 424 |
| `mx_077` | 9 | 14 | `[519/1000, 13/25]` | `[139/100, 7/5]` | `[5/4, 7/4]` | 375 |
| `mx_078` | 9 | 14 | `[519/1000, 13/25]` | `[141/100, 36/25]` | `[5/4, 27/20]` | 463 |
| `mx_079` | 9 | 14 | `[519/1000, 13/25]` | `[141/100, 36/25]` | `[8/5, 7/4]` | 377 |
| `mx_080` | 9 | 14 | `[1039/2000, 13/25]` | `[7/5, 141/100]` | `[5/4, 7/4]` | 518 |
| `mx_081` | 9 | 14 | `[13/25, 523/1000]` | `[69/50, 141/100]` | `[5/4, 7/4]` | 1994 |
| `mx_082` | 9 | 14 | `[13/25, 523/1000]` | `[141/100, 73/50]` | `[5/4, 27/20]` | 1147 |
| `mx_083` | 9 | 14 | `[13/25, 523/1000]` | `[141/100, 73/50]` | `[8/5, 7/4]` | 720 |
| `mx_084` | 9 | 14 | `[523/1000, 1049/2000]` | `[71/50, 143/100]` | `[5/4, 7/4]` | 712 |
| `mx_085` | 9 | 14 | `[523/1000, 263/500]` | `[27/20, 71/50]` | `[-20, 5/4]` | 698 |
| `mx_086` | 9 | 14 | `[523/1000, 263/500]` | `[27/20, 71/50]` | `[5/4, 7/4]` | 1028 |
| `mx_087` | 9 | 14 | `[523/1000, 263/500]` | `[143/100, 147/100]` | `[5/4, 27/20]` | 881 |
| `mx_088` | 9 | 14 | `[523/1000, 263/500]` | `[143/100, 147/100]` | `[8/5, 7/4]` | 653 |
| `mx_089` | 9 | 14 | `[1049/2000, 263/500]` | `[71/50, 143/100]` | `[5/4, 7/4]` | 410 |
| `mx_090` | 9 | 14 | `[263/500, 53/100]` | `[7/5, 36/25]` | `[5/4, 7/4]` | 1783 |
| `mx_091` | 9 | 14 | `[263/500, 53/100]` | `[36/25, 149/100]` | `[5/4, 13/10]` | 935 |
| `mx_092` | 9 | 14 | `[263/500, 53/100]` | `[36/25, 149/100]` | `[33/20, 7/4]` | 922 |
| `mx_093` | 9 | 14 | `[53/100, 213/400]` | `[143/100, 73/50]` | `[5/4, 7/4]` | 1107 |
| `mx_094` | 9 | 14 | `[53/100, 107/200]` | `[7/5, 73/50]` | `[-20, 5/4]` | 764 |
| `mx_095` | 9 | 14 | `[53/100, 107/200]` | `[73/50, 151/100]` | `[5/4, 13/10]` | 956 |
| `mx_096` | 9 | 14 | `[53/100, 107/200]` | `[73/50, 151/100]` | `[33/20, 7/4]` | 719 |
| `mx_097` | 9 | 14 | `[213/400, 107/200]` | `[143/100, 73/50]` | `[5/4, 7/4]` | 755 |
| `mx_098` | 9 | 14 | `[107/200, 43/80]` | `[29/20, 293/200]` | `[5/4, 7/4]` | 768 |
| `mx_099` | 9 | 14 | `[107/200, 43/80]` | `[293/200, 37/25]` | `[5/4, 13/10]` | 549 |
| `mx_100` | 9 | 14 | `[107/200, 43/80]` | `[293/200, 37/25]` | `[3/2, 7/4]` | 518 |
| `mx_101` | 9 | 14 | `[107/200, 43/80]` | `[37/25, 153/100]` | `[5/4, 13/10]` | 967 |
| `mx_102` | 9 | 14 | `[107/200, 43/80]` | `[37/25, 153/100]` | `[33/20, 7/4]` | 714 |
| `mx_103` | 9 | 14 | `[107/200, 27/50]` | `[7/5, 29/20]` | `[-20, 5/4]` | 648 |
| `mx_104` | 9 | 14 | `[107/200, 27/50]` | `[7/5, 29/20]` | `[5/4, 7/4]` | 990 |
| `mx_105` | 9 | 14 | `[107/200, 27/50]` | `[29/20, 37/25]` | `[-20, 5/4]` | 701 |
| `mx_106` | 9 | 14 | `[107/200, 27/50]` | `[37/25, 153/100]` | `[7/4, 25]` | 447 |
| `mx_107` | 9 | 14 | `[43/80, 27/50]` | `[29/20, 37/25]` | `[5/4, 7/4]` | 772 |
| `mx_108` | 9 | 14 | `[43/80, 27/50]` | `[37/25, 301/200]` | `[5/4, 13/10]` | 786 |
| `mx_109` | 9 | 14 | `[43/80, 27/50]` | `[37/25, 153/100]` | `[33/20, 7/4]` | 761 |
| `bm_01` | 9 | 14 | `[259/500, 5183/10000]` | `[353/250, 14133/10000]` | `[-25, 71/50]` | 199 |
| `bm_02` | 9 | 14 | `[259/500, 5183/10000]` | `[353/250, 14133/10000]` | `[37/25, 25]` | 279 |

#### Re-certified N2 localization tiles (`n2_6652`, converted from #6652 [14])

| ID | $\Lambda$ | $\ell_*$ | $\Delta_\sigma$ interval | $\Delta_\varepsilon$ interval | Mode | Leaves |
| --- | --- | --- | --- | --- | --- | --- |
| `n2_01` | 9 | 16 | `[1001/2000, 1019/2000]` | `[1/2, 23/25]` | exclude | 33 |
| `n2_02` | 9 | 16 | `[1001/2000, 251/500]` | `[23/25, 1]` | exclude | 44 |
| `n2_03` | 9 | 16 | `[1001/2000, 251/500]` | `[1, 109/100]` | exclude | 45 |
| `n2_04` | 9 | 16 | `[1001/2000, 251/500]` | `[109/100, 38/25]` | exclude | 54 |
| `n2_05` | 9 | 16 | `[1001/2000, 1019/2000]` | `[38/25, 3]` | exclude | 40 |
| `n2_06` | 9 | 16 | `[251/500, 1011/2000]` | `[23/25, 1]` | exclude | 42 |
| `n2_07` | 9 | 16 | `[251/500, 1011/2000]` | `[1, 59/50]` | exclude | 42 |
| `n2_08` | 9 | 16 | `[251/500, 1011/2000]` | `[59/50, 38/25]` | exclude | 42 |
| `n2_09` | 9 | 16 | `[1011/2000, 1019/2000]` | `[23/25, 1]` | exclude | 38 |
| `n2_10` | 9 | 16 | `[1011/2000, 263/500]` | `[1, 59/50]` | exclude | 81 |
| `n2_11` | 9 | 16 | `[1011/2000, 1019/2000]` | `[27/20, 38/25]` | exclude | 42 |
| `n2_12` | 9 | 16 | `[1019/2000, 263/500]` | `[1/2, 43/50]` | exclude | 34 |
| `n2_13` | 9 | 16 | `[1019/2000, 263/500]` | `[43/50, 1]` | exclude | 44 |
| `n2_14` | 9 | 16 | `[1019/2000, 257/500]` | `[59/50, 63/50]` | exclude | 53 |
| `n2_15` | 9 | 16 | `[1019/2000, 13/25]` | `[37/25, 8/5]` | exclude | 42 |
| `n2_16` | 9 | 16 | `[1019/2000, 27/50]` | `[8/5, 3]` | exclude | 38 |
| `n2_17` | 9 | 16 | `[257/500, 263/500]` | `[59/50, 63/50]` | exclude | 57 |
| `n2_18` | 9 | 16 | `[13/25, 523/1000]` | `[37/25, 77/50]` | exclude | 38 |
| `n2_19` | 9 | 16 | `[13/25, 263/500]` | `[77/50, 8/5]` | exclude | 34 |
| `n2_20` | 9 | 16 | `[523/1000, 1049/2000]` | `[37/25, 151/100]` | exclude | 36 |
| `n2_21` | 9 | 16 | `[523/1000, 263/500]` | `[151/100, 77/50]` | exclude | 36 |
| `n2_22` | 9 | 16 | `[263/500, 63/100]` | `[1/2, 37/50]` | exclude | 40 |
| `n2_23` | 9 | 16 | `[263/500, 531/1000]` | `[37/50, 1]` | exclude | 37 |
| `n2_24` | 9 | 16 | `[263/500, 27/50]` | `[1, 13/10]` | exclude | 56 |
| `n2_25` | 9 | 16 | `[531/1000, 27/50]` | `[37/50, 1]` | exclude | 39 |
| `n2_26` | 9 | 16 | `[27/50, 63/100]` | `[37/50, 87/100]` | exclude | 49 |
| `n2_27` | 9 | 16 | `[27/50, 63/100]` | `[21/10, 3]` | exclude | 42 |
| `n2_28` | 9 | 16 | `[63/100, 3/4]` | `[31/50, 87/100]` | exclude | 61 |
| `n2_29` | 9 | 16 | `[63/100, 3/4]` | `[49/40, 71/40]` | exclude | 95 |
| `n2_30` | 9 | 16 | `[63/100, 3/4]` | `[51/20, 3]` | exclude | 47 |
| `n2_31` | 9 | 16 | `[3/4, 22/25]` | `[31/50, 87/100]` | exclude | 77 |
| `n2_32` | 9 | 16 | `[3/4, 22/25]` | `[49/40, 51/20]` | exclude | 109 |
| `n2_33` | 9 | 16 | `[22/25, 47/50]` | `[1/2, 1]` | exclude | 53 |
| `n2_34` | 9 | 16 | `[22/25, 47/50]` | `[1, 3]` | exclude | 65 |
| `n2_35` | 9 | 16 | `[47/50, 1]` | `[1/2, 1]` | exclude | 66 |
| `n2_36` | 9 | 16 | `[47/50, 1]` | `[1, 49/40]` | exclude | 63 |
| `n2_37` | 9 | 16 | `[47/50, 1]` | `[49/40, 3]` | exclude | 65 |
| `n2_38` | 9 | 16 | `[1, 11/10]` | `[1/2, 31/50]` | exclude | 147 |
| `n2_39` | 9 | 16 | `[1, 21/20]` | `[31/50, 1]` | exclude | 78 |
| `n2_40` | 9 | 16 | `[1, 11/10]` | `[29/20, 21/10]` | exclude | 143 |
| `n2_41` | 9 | 16 | `[1, 11/10]` | `[21/10, 3]` | exclude | 143 |
| `n2_42` | 9 | 16 | `[21/20, 11/10]` | `[31/50, 1]` | exclude | 92 |
| `n2_43` | 11 | 16 | `[1011/2000, 1019/2000]` | `[59/50, 253/200]` | exclude | 57 |
| `n2_44` | 11 | 16 | `[1011/2000, 1019/2000]` | `[253/200, 27/20]` | exclude | 68 |
| `n2_45` | 11 | 16 | `[1049/2000, 263/500]` | `[37/25, 151/100]` | exclude | 43 |
| `n2_46` | 11 | 16 | `[263/500, 27/50]` | `[13/10, 8/5]` | exclude | 63 |
| `n2_47` | 11 | 16 | `[27/50, 63/100]` | `[87/100, 1]` | exclude | 179 |
| `n2_48` | 11 | 16 | `[27/50, 63/100]` | `[1, 29/20]` | exclude | 154 |
| `n2_49` | 11 | 16 | `[27/50, 117/200]` | `[29/20, 71/40]` | exclude | 167 |
| `n2_50` | 11 | 16 | `[27/50, 63/100]` | `[71/40, 21/10]` | exclude | 164 |
| `n2_51` | 11 | 16 | `[117/200, 63/100]` | `[29/20, 71/40]` | exclude | 91 |
| `n2_52` | 11 | 16 | `[63/100, 3/4]` | `[1/2, 31/50]` | exclude | 110 |
| `n2_53` | 11 | 16 | `[63/100, 3/4]` | `[87/100, 1]` | exclude | 261 |
| `n2_54` | 11 | 16 | `[63/100, 3/4]` | `[1, 49/40]` | exclude | 176 |
| `n2_55` | 11 | 16 | `[63/100, 3/4]` | `[71/40, 51/20]` | exclude | 214 |
| `n2_56` | 11 | 16 | `[3/4, 22/25]` | `[1/2, 31/50]` | exclude | 292 |
| `n2_57` | 11 | 16 | `[3/4, 22/25]` | `[87/100, 1]` | exclude | 139 |
| `n2_58` | 11 | 16 | `[3/4, 22/25]` | `[1, 49/40]` | exclude | 267 |
| `n2_59` | 11 | 16 | `[3/4, 22/25]` | `[51/20, 3]` | exclude | 165 |
| `n2_60` | 11 | 16 | `[1, 11/10]` | `[1, 49/40]` | exclude | 412 |
| `n2_61` | 11 | 16 | `[1, 11/10]` | `[49/40, 29/20]` | exclude | 417 |

---

## 6. Trusted Computing Base, Verification Protocol, and Limitations

### 6.1. Trusted computing base (TCB)

The proof does **not** trust any floating-point solver, optimizer, or search script (the candidate integer functionals in `certificates.json` were discovered using `arb`-whitened linear programming and second-order cone programming with cutting-plane refinement, and are treated purely as untrusted integer witnesses). The TCB consists solely of:

1. **Mathematical premises:** The standard 3D CFT axiom set $(A_0)$, the stated spectral hypotheses $(H_\varepsilon)$, $(H_0)$, or $(H_1)$, the published quadratic conformal Casimir PDE [1, eqs. (2.3)–(2.4); 4, eqs. (2.3), (2.5), (2.7)], the published fourth-order diagonal conformal-block ODE and its $z \to 0$ analyticity [4, eqs. (1.7), (2.2), (2.4), (2.13a), (2.14), (2.16)], and the published radial-quantization convergence and spin-selection framework [2, §§2, 5.2; 3, eqs. (2.15), (3.2)–(3.3)]. **No unrefereed preprint is used as a proof premise:** [10], [11], and [12] are cited strictly for context and comparison. Likewise, the 61 integer functionals from accepted submission #6652 [14] are imported only as untrusted integer witnesses (converted to the $[a^m b^{2n}]$ basis) and are independently re-certified from scratch by `verify.py`.
2. **Software and arithmetic:** The CPython 3 runtime (standard-library modules `fractions`, `hashlib`, `json` only), the `python-flint` library (version `0.9.0`, wrapping FLINT/Arb rigorous midpoint-radius ball arithmetic: `arb`, `arb_poly`, `arb_series`, `arb_mat`), and the single self-contained script `verify.py` (which contains zero `float` literals, zero `float()` calls, zero `assert` statements, zero `math` imports, and rejects floating-point JSON tokens, non-finite constants, and duplicate JSON keys on load). Unlike the exact $\mathbb{Q}(\sqrt{2})$ integer-scaled Bernstein arithmetic used in #4312 [13] (with `flint.arb` for $(4r_*)^{\Delta_\varepsilon}$ and outward square roots) and exact $\mathbb{Z}[\sqrt{2}]$ Bernstein arithmetic in #6652 [14], Stage 3 here relies on rigorous `flint.arb` ball arithmetic (at working precisions $180, 200, 260, 280$ bits and radial truncations $N = 36, 44, 52, 56$ for $\Lambda = 7, 9, 11, 13$, respectively), while Stages 1 and 4 (algebraic identities, stratified coverage, and outward-rounded decimal squaring) run in exact `fractions.Fraction` arithmetic (with 120-bit `flint.arb` used in Stage 4 only to verify the quoted square-root width-reduction ratios). There is no Lean or proof-assistant formalization.
3. **Independent sanity checks and negative controls:** Stage 2 checks nine independent calibrations (2a–2i, at $\Lambda = 7$): weighted-degree vanishing, the 3D free massless scalar $\langle\phi\phi\phi\phi\rangle$ crossing equations ($p_{1,0} = 2$, and $p_{2k+1, 2k} = 4^{1-2k}$ for $1 \le k \le 30$, residual $< 10^{-30}$ across all 10 $\Lambda = 7$ components), two decoupled 3D generalized free fields at $(\Delta_1, \Delta_2) = (13/25, 141/100)$ across all 30 components of mixed crossing equations 3–5 ($2n + \ell < 20$, residual $< 10^{-6}$), the exact free-scalar limit $g_{1/2, 0}^{\pm 1/2, -1/2} = u^{1/4}$ (residual $< 10^{-45}$), the $\tau \to 1$ fake-primary limit for $\ell = 1, 2, 3$ (residual $< 10^{-18}$), pole-cleared versus uncleared isolated scalar jets and agreement with `Ck` (residual $< 10^{-40}$), `Ck_tail` versus `Ck_fixed_L` at $(\ell, \ell_*, \tau) = (20, 12, 7/3)$ (residual $< 10^{-40}$), `bern1_det`/`bern2_det` consistency (residual $< 10^{-45}$), and order-$4$ isolated plus order-$3$ odd-sector Taylor-enclosure containment. Stage 5 executes nine fail-closed negative-control and tamper tests (tampered SHA-256, JSON floating-point token, sign-flipped mixed and single functionals, the physical Ising ratio $r = 14569/10000$ and $p_\varepsilon = 11064/10000$ on $R_{\mathrm{bench}}$, and missing-tile gaps in `eeee`, `n2_6652`, and `bench_mixed`), verifying that every one is `REJECTED`.

### 6.2. Scope, conditional status, and limitations

- **Partial result for PC-10886:** PC-10886 asks for exact closed-form constants or an exact finite/integrable analytic system determining $(\Delta_\sigma, \Delta_\varepsilon, \lambda_{\sigma\sigma\varepsilon}, \lambda_{\varepsilon\varepsilon\varepsilon})$. This work does not provide such a system; it establishes certified continuous-region two-sided intervals addressing block N6 (in particular the previously open $\lambda_{\varepsilon\varepsilon\varepsilon}$ rung, together with substantially narrower $\lambda_{\sigma\sigma\varepsilon}$ intervals).
- **Physical 3D Ising identification and the spin-$2$ gap:** We do not prove that the scaling limit of the critical 3D ferromagnetic lattice Ising model exists or satisfies $(A_0)$, $(H_0)$, or $(H_1)$. In Theorem 3, the spin-$2$ gap $\Delta_{T'} \ge 11/2 = 5.5$ (and the initial window $\Delta_\sigma \in [1001/2000, 11/10]$) is an explicit conditional hypothesis inherited from the N1/N2 single-correlator localization; notably, [9, Table 6] lists the expected numerical value $\Delta_{T'} = 5.499(17)$, whose quoted uncertainty straddles $5.5$. Theorems 2 and 4 drop $\Delta_{T'} \ge 11/2$ (and any stress-tensor assumption) completely, at the cost of assuming $(\Delta_\sigma, \Delta_\varepsilon)$ lies in the stated rectangle ($R_{\mathrm{Reeh}}$, $R_{6652}$, or $R_{\mathrm{bench}}$).
- **Conditional status of $R_{\mathrm{bench}}$:** In Theorem 4, membership $(\Delta_\sigma, \Delta_\varepsilon) \in R_{\mathrm{bench}} = [0.5180, 0.5183] \times [1.4120, 1.4133]$ is **independently assumed** (matching the conditional benchmark box of #4312 [13, Corollary 1]); it is not deduced from $R_{\mathrm{Reeh}}$ or from Theorem 3.
- **Comparison with high-$\Lambda$ numerical bootstrap:** Our certified intervals remain orders of magnitude wider than the uncertified high-$\Lambda$ numerical bootstrap determinations of [7, eqs. (3.3)–(3.5)], [9, Table 1], and the later unrefereed preprint [12, Table 1] (submitted 17 Dec 2026, $\Lambda = 51$, aggressive gap assumptions). Their advantage is complete, continuous-region, untruncated-spectrum, interval-certified rigor at modest derivative order ($\Lambda \in \{7, 9, 11, 13\}$). Note also that in [9, Table 1], only the uncertainties on $\Delta_\sigma = 0.518148806(\mathbf{24})$ and $\Delta_\varepsilon = 1.41262528(\mathbf{29})$ are set in bold; the OPE entries $\lambda_{\sigma\sigma\varepsilon} = 1.05185373(11)$ and $\lambda_{\varepsilon\varepsilon\varepsilon} = 1.53244304(58)$ are non-bold and come from the axis-aligned bounding box of a sampled cloud of allowed points in $\mathbb{R}^7$ derived from 41 allowed $\Lambda = 43$ points under the gap assumptions of [9, Table 6] (see [9, §5.2, Fig. 7]; including $\Delta_{T'} \ge 4$ and $\tau \ge 1 + 10^{-6}$).
- **Why $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ alone was not used for a lower bound (exploratory remark, not a theorem):** In exploratory single-correlator LP probes of $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ at $\Delta_\varepsilon \approx 1.4126253$ with $\Delta_{\varepsilon'} \ge 3$, no positive lower bound on $\lambda_{\varepsilon\varepsilon\varepsilon}^2$ was obtained up to $\Lambda = 15$ (even with $\Delta_{T'} \ge 11/2$), and in any case $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ depends only on $\lambda_{\varepsilon\varepsilon\varepsilon}^2$ and cannot determine the sign of $\lambda_{\varepsilon\varepsilon\varepsilon}$. We therefore use $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ only for the coarse upper bound of Proposition 1, and obtain both the sign $\lambda_{\varepsilon\varepsilon\varepsilon} > 0$ and the tight two-sided bounds from the mixed $(\sigma, \varepsilon)$ system (note that the single-correlator $\langle\varepsilon\varepsilon\varepsilon\varepsilon\rangle$ probe is reported solely as motivation, not as a certified no-go theorem).
- **Uncertified $\Delta_\sigma$ outside $[1001/2000, 11/10]$ and $\Delta_\varepsilon \in (1/2, 3)$ without $\Delta_{T'} \ge 11/2$:** Theorem 3 does not cover $\Delta_\sigma \in [1/2, 1001/2000) \cup (11/10, 3)$, and we do not certify a standalone mixed-correlator localization from $\Delta_\varepsilon \in (1/2, 3)$ into $R_{\mathrm{Reeh}}$ without $\Delta_{T'} \ge 11/2$ (which belongs to blocks N3/N4). Any future certified $(H_0)$ localization into $R_{\mathrm{Reeh}}$ (or $R_{6652}$) immediately composes with Theorem 2 to drop $\Delta_{T'} \ge 11/2$ altogether.

---

## References

All 12 arXiv sources (opened as arXiv PDFs, with titles and version dates taken verbatim from arXiv) and both accepted Physics Commons submissions below were directly opened and inspected; all 9 published journal DOIs were checked against Crossref (`filter=updates:`, 0 errata/updates recorded as of 2026-12-25). Entries [10], [11], and [12] are unrefereed preprints (no journal DOI) and are **never used as proof premises**.

1. F. A. Dolan and H. Osborn, *Conformal Partial Waves and the Operator Product Expansion*, Nucl. Phys. B **678** (2004) 491–507, DOI: `10.1016/j.nuclphysb.2003.11.016`, [arXiv:hep-th/0309180v2](https://arxiv.org/abs/hep-th/0309180v2) (9 Mar 2016).
2. Duccio Pappadopulo, Slava Rychkov, Johnny Espin, and Riccardo Rattazzi, *OPE Convergence in Conformal Field Theory*, Phys. Rev. D **86** (2012) 105043, DOI: `10.1103/PhysRevD.86.105043`, [arXiv:1208.6449v3](https://arxiv.org/abs/1208.6449v3) (12 Jun 2015).
3. Matthijs Hogervorst and Slava Rychkov, *Radial Coordinates for Conformal Blocks*, Phys. Rev. D **87** (2013) 106004, DOI: `10.1103/PhysRevD.87.106004`, [arXiv:1303.1111v2](https://arxiv.org/abs/1303.1111v2) (21 Mar 2013).
4. Matthijs Hogervorst, Hugh Osborn, and Slava Rychkov, *Diagonal Limit for Conformal Blocks in d Dimensions*, JHEP **08** (2013) 014, DOI: `10.1007/JHEP08(2013)014`, [arXiv:1305.1321v3](https://arxiv.org/abs/1305.1321v3) (28 Oct 2015).
5. Filip Kos, David Poland, and David Simmons-Duffin, *Bootstrapping Mixed Correlators in the 3D Ising Model*, JHEP **11** (2014) 109, DOI: `10.1007/JHEP11(2014)109`, [arXiv:1406.4858v1](https://arxiv.org/abs/1406.4858v1) (18 Jun 2014).
6. Slava Rychkov and Pierre Yvernay, *Remarks on the Convergence Properties of the Conformal Block Expansion*, Phys. Lett. B **753** (2016) 682–686, DOI: `10.1016/j.physletb.2016.01.004`, [arXiv:1510.08486v1](https://arxiv.org/abs/1510.08486v1) (28 Oct 2015).
7. Filip Kos, David Poland, David Simmons-Duffin, and Alessandro Vichi, *Precision Islands in the Ising and $O(N)$ Models*, JHEP **08** (2016) 036, DOI: `10.1007/JHEP08(2016)036`, [arXiv:1603.04436v1](https://arxiv.org/abs/1603.04436v1) (14 Mar 2016).
8. Kausik Ghosh and Zechuan Zheng, *Numerical Conformal bootstrap with Analytic Functionals and Outer Approximation*, JHEP **09** (2024) 143, DOI: `10.1007/JHEP09(2024)143`, [arXiv:2307.11144v3](https://arxiv.org/abs/2307.11144v3) (29 Aug 2024).
9. Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Alexandre Homrich, Petr Kravchuk, Aike Liu, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Bootstrapping the 3d Ising Stress Tensor*, JHEP **03** (2025) 136, DOI: `10.1007/JHEP03(2025)136`, [arXiv:2411.15300v2](https://arxiv.org/abs/2411.15300v2) (10 Mar 2025).
10. Marten Reehorst, *Region bounds, error margins and certified positivity in the numerical conformal bootstrap; Or the first mathematically rigorous bounds on the 3d Ising CFT critical exponents*, unrefereed preprint (no journal DOI; not used as a proof premise), [arXiv:2610.20701v1](https://arxiv.org/abs/2610.20701v1) (14 Oct 2026).
11. Li-Yuan Chiang and David Poland, *Conformal Bootstrap Unblocked*, unrefereed preprint (no journal DOI; not used as a proof premise), [arXiv:2611.07004v1](https://arxiv.org/abs/2611.07004v1) (4 Nov 2026).
12. Cyuan-Han Chang, Vasiliy Dommes, Rajeev S. Erramilli, Petr Kravchuk, Matthew S. Mitchell, David Poland, and David Simmons-Duffin, *Spectra and Correlators in the 3d Ising CFT*, unrefereed preprint (no journal DOI; not used as a proof premise), [arXiv:2612.29505v1](https://arxiv.org/abs/2612.29505v1) (17 Dec 2026).
13. Xiao Huang, *Certified $\mathbb{Q}(\sqrt{2})$ Bounds on $\lambda_{\sigma\sigma\epsilon}$ and 3D Ising Monte Carlo Audit* (Physics Commons accepted submission #4312, PC-10886, Grade B, 2026-12-22), https://github.com/OpenRSI-Foundation/physics-commons/issues/4312 (materials: https://github.com/xiaohuang-6/pc-10886-3d-ising-bootstrap-lambda-sse/tree/5da13683f99632b9cb051e06a761bdc562a4d6ac).
14. Bo Chen, *Certified wider-window and tighter 3D Ising conformal-bootstrap enclosure* (Physics Commons accepted submission #6652, PC-10886, block N2, Grade B, 2026-12-24), https://github.com/OpenRSI-Foundation/physics-commons/issues/6652 (materials: https://github.com/bochencs/pc10886-3d-ising-bootstrap-wider-window-n2/tree/05927cfa4ac309f3e62061de8c3c47c4a863c18a ; no standalone `LICENSE` file, submitted under Physics Commons default CC BY 4.0 / Apache-2.0 Contributor Terms).
