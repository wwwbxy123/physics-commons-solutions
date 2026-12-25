# PC-12229: Higher Milnor–Massey Helicities and Magnetic Energy Bounds

- **Problem:** PC-12229 (ID PC-012229), *A hierarchy of higher helicities that bounds magnetic energy*
- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-12229
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`; no checking program for this problem).

## Summary of Results

Let $(M, \mu)$ be a compact, connected, oriented smooth three-manifold (closed or with smooth boundary) and let $B \in \mathfrak{X}^\infty_{\mathrm{ex}}(M, \mu)$ be a smooth exact divergence-free vector field ($\iota_B \mu = dA$, $j_{\partial M}^* A = 0$), with magnetic energy $E_g(B) = \frac{1}{2} \int_M |B|_g^2 \, d\mu$ for a compatible Riemannian metric $g$. All proofs in `proof.md` are self-contained (using only standard differential topology, Hodge theory, and elliptic regularity; no unrefereed preprint is load-bearing).

1. **Theorem A (No-go for raw $d$-linear helicities and sharpness, all $(M, \mu, g)$, all $d \ge 3$).** For every $n = m^2$ (even $m \ge 2$), explicit strictly Brunnian zero-framed periodic-orbit flux-tube families in a fixed three-ball $B_0 \subset \operatorname{int}(M)$ with uniformly bounded $\|B\|_{L^\infty(M, g)}$, uniform pairwise tube separation $\ge \delta_d > 0$, and $H_1 = \dots = H_{d-1} = 0$ achieve:
   - asymmetric fluxes $(1, \dots, 1, 1/n)$ with $\bar\mu_{1\dots d} = n^{d-1}$ and $|\mathsf{M}_{1\dots d}| = n^{d-2} \to \infty$ (rescaling gives $|\mathsf{M}_{1\dots d}| = 1$ with $\|B\|_{L^\infty} \to 0$ and $E_g \to 0$);
   - equal fluxes $(1/n, \dots, 1/n)$ with $\bar\mu_{1\dots d} = n^{2(d-1)}$.
   This proves that both flux-homogeneity degree $2(d - 1)$ and the factor $\Phi_{\min}^{d-2}$ (vanishing like $O(t^{d-1})$ along $t = (2j)^{-2} \to 0^+$ in each single-flux slot) are sharp.
2. **Theorem B (No-go for regular $C^1$ invariants on fixed-helicity sets, all $(M, \mu)$, all $c \in \mathbb{R}$).** Every $\mathrm{SDiff}_0(M, \mu)$-invariant regular $C^1$ functional (smooth 1-form kernel continuous from $C^\infty$ to $C^2$) on an $\mathrm{SDiff}_0$-invariant open subset $\mathcal{U} \subseteq \mathcal{Z}_c := \{H_1 = c\} \setminus \{0\}$ is locally constant, and $\mathcal{Z}_c$ is smoothly path-connected, so every such functional on $\mathcal{Z}_c$ (in particular $\{H_1 = 0\} \setminus \{0\}$) is constant. This extends the $k = \infty$ case of Khesin–Peralta-Salas–Yang (2022) to fixed-helicity subsets and manifolds with boundary.
3. **Theorem C (Sharp-exponent $\mathrm{SDiff}$-uniform $L^{3/2}$ and $L^2$ bounds, all $d \ge 2$).** Defining $H_d(B) := \sup_{\mathcal{T} \in \mathcal{A}_d(B)} \Phi_{\min}(\mathcal{T})^{d-2} |\mathsf{M}_{1\dots d}(B; \mathcal{T})|$ over ball-contained $(d - 1)$-unlinked $d$-tuples of disjoint nonzero-flux periodic-orbit flux tubes, we prove $\Phi_{\min}^{d-2} |\mathsf{M}_{1\dots d}| \le C_d(M, g) \|B\|_{L^{3/2}(M, g)}^{2(d-1)}$ and $\inf_{\varphi \in \mathrm{SDiff}(M, \mu)} E_g(\varphi_* B) \ge c_d(M, g) H_d(B)^{1/(d-1)}$ for every $M \in \mathcal{M}_{\mathrm{sharp}}$ (all $M$ with $H_1(M; \mathbb{R}) = 0$, compact domains in $\mathbb{R}^3$, $S^3$, or closed oriented three-manifolds with $b_1 \le 1$, flat, hyperbolic, and spherical three-manifolds, $\Sigma_\gamma \times S^1$ for all $\gamma \ge 0$, compact connected conformal quotients of open subsets of $S^3$, and their compact connected codimension-0 submanifolds). Sharpness refers to the degree $2(d - 1)$, exponent $1/(d - 1)$, and $\Phi_{\min}^{d-2}$ scaling, not to the numerical constants $C_d$. On $\mathbb{R}^3$ and round $S^3$ (induced metric), $C_d$ is explicit and universal ($C_2 \le 5 \cdot 2^{-4/3}$, $C_3 \le 50267$; at $d = 2$ in $\mathbb{R}^3$, Freedman–He already gives the smaller constant $\frac{1}{2}(\pi/16)^{1/3}$). On closed $M$ with $H_1(M; \mathbb{R}) = 0$, the bound also holds for all (not necessarily ball-contained) tuples via $H_d^{\mathrm{amb}}(B)$.
4. **Theorem D (Arbitrary $(M, \mu)$).** For every compact, connected, oriented $(M, \mu, g)$: (1) at $d = 2$, $|\mathsf{M}_{12}| \le C_2 \|B\|_{L^{3/2}(T_1)} \|B\|_{L^{3/2}(T_2)}$ for arbitrary (possibly non-periodic/ergodic) disjoint ball-contained $B$-invariant solid tori; (2) at $d = 3$, $\inf_\varphi E_g(\varphi_* B) \ge c_3 \widetilde{H}_3(B)^{1/3}$ where $\widetilde{H}_3 = \sup_{\mathcal{A}_3(B)} \Phi_{\min}^3 |\mathsf{M}_{123}|$ (and the sharp-exponent $H_3(B)^{1/2}$ whenever $M$ embeds in a closed oriented $\widehat{M}$ with vanishing triple cup product on $H^1$); (3) for all $d \ge 2$, $\inf_\varphi E_g(\varphi_* B) \ge c_d^{\mathrm{sat}}(M, g) H_d^{\mathrm{sat}}(B)$ for the saturated hierarchy $H_d^{\mathrm{sat}}(B) := \sup_{\mathcal{A}_d(B)} \Phi_{\min}^2 |\bar\mu_{1\dots d}| / (1 + |\bar\mu_{1\dots d}|)$.
5. **Corollary E (Hierarchy properties and strict separation).** Both $H_k$ (on $\mathcal{M}_{\mathrm{sharp}}$) and $H_k^{\mathrm{sat}}$ (on all $M$) are finite, metric-independent, $\mathrm{SDiff}(M, \mu)$-invariant on all of $\mathfrak{X}^\infty_{\mathrm{ex}}(M, \mu)$, and strictly separated by Milnor–Massey order using zero-framed periodic-orbit flux tubes: opposite-sign Hopf links ($k = 2$), Borromean rings ($k = 3$), Theorem A's $k$-component strictly Brunnian families (all $k \ge 3$), and the two-component Whitehead link ($k = 4$, via parallel sub-tube splitting, $\bar\mu_{1122} = \pm 1$). In $\mathbb{R}^3$, positive $\mathrm{SDiff}$-uniform energy lower bounds for these configurations are already known from Freedman and He (see below).

## Comparison with Freedman–He

As presented in Arnold and Khesin (1998, 1st ed., Ch. III, §5, pp. 162–167: Theorem 5.3, eqs. (5.3)–(5.4), Theorem 5.9, Corollaries 5.10–5.11, Theorem 5.12, Definition 5.13, and Remark 5.14), Freedman and He already give an $\mathrm{SDiff}$-uniform positive energy lower bound on compact domains $M \subset (\mathbb{R}^3, g_{\mathrm{Euc}})$ for any link $L = (L_1, \dots, L_k)$ of $B$-invariant solid tori (with $E_g = \frac{1}{2} E_2$, for $\varphi \in \mathrm{SDiff}(M, \mu)$ preserving the ambient link type, in particular all ball-contained links):
$$E_g(\varphi_* B) \ge \left(\frac{2}{\pi \, \mu(M)}\right)^{1/3} \left(\sum_{i=1}^k \mathrm{ac}(L_i, L) \, |\Phi_i|\right) \Phi_{\min},$$
with $\mathrm{ac}(L_i, L) \ge 1$ whenever $L_i$ is not a trivial component split from the rest of $L$ (including Borromean, nontrivial Brunnian, and Whitehead links). Section 1.4 of `proof.md` gives the full comparison and a per-result prior-art status table:

- **Where Freedman–He is stronger (in $\mathbb{R}^3$):** it applies to arbitrary divergence-free fields tangent to $\partial T_i$ (not only periodic-orbit tubes), covers all nonsplit links (including Milnor-trivial ones) and single nontrivial knots ($\mathrm{ac}(K) \ge 2 \, \mathrm{genus}(K) - 1$), gives the stronger fixed-link flux factor $(\sum_i |\Phi_i|)\Phi_{\min} \ge d \Phi_{\min}^2$ (dominating Theorem D(3)'s $\Phi_{\min}^2$ and, by AM–GM, Theorem C's flux factor when $|\bar\mu_{1\dots d}| = O(1)$), and gives a smaller $d = 2$ constant $\frac{1}{2}(\pi/16)^{1/3} < 5 \cdot 2^{-4/3}$. In $\mathbb{R}^3$, Theorem D(1) follows from Freedman–He with a smaller constant and Theorem D(3) is subsumed; the conformal-covering lift of Section 5.4 would also transfer the Euclidean $L^{3/2}$ bound to ball-contained links in manifolds with a cover conformally embedded in $\mathbb{R}^3$ or $S^3$.
- **What Theorems C, D, and Corollary E add:** (a) explicit quantitative growth in $|\bar\mu_{1\dots d}|^{1/(d-1)}$ (Theorem C) and $|\mathsf{M}_{123}|^{1/3}$ (Theorem D(2)): on Theorem A's unit-flux rescaling $n B_{\mathrm{eq}}^{(n)}$ ($\bar\mu_{1\dots d} = n^{2(d-1)}$), the explicit $\mathrm{ac} \ge 1$ floor stays proportional to $d$ while Theorem C gives $\ge c_d n^2$ (matching $E_g = O_d(n^2)$), whereas on $B^{(n)}$ and $B_{\mathrm{eq}}^{(n)}$ the $\mathrm{ac} \ge 1$ floor decays as $O(n^{-1})$ and $d n^{-2}$ while Theorem C stays $\ge c_d > 0$ (we compare against the $\mathrm{ac} \ge 1$ floor, not the uncomputed $\mathrm{ac}(L_i, L)$ itself, which may grow with $n$; for $d$-component links in $\mathbb{R}^3$, Komendarczyk and Michaelides (2019, Theorem A and §5) also give a planar-projection crossing-number bound $\ge \frac{d-1}{3}[\bar\mu(L)]^{1/(d-1)}$ without treating vector fields or energy); (b) ambient manifolds without Euclidean Gauss kernels or planar projections, including all $M$ with $H_1(M; \mathbb{R}) = 0$, closed $b_1(\widehat{M}) \le 1$ manifolds and their compact domains (e.g. Anosov torus bundles), non-ball-contained tuples in closed rational homology three-spheres ($H_d^{\mathrm{amb}}$), and all compact, connected, oriented $(M, \mu)$ in Theorem D; and (c) an intrinsic, metric-independent, graded Milnor–Massey hierarchy (rather than metric-dependent $Cr$, orbit-infimum $Cr_{\mathrm{top}}$, or ungraded $\mathrm{ac}(L_i, L)$), strictly separated by order in Corollary E.

## Main Limitations (Open Parts)

- For $k \ge 3$, $H_k$ and $H_k^{\mathrm{sat}}$ vanish on fields without periodic-orbit flux tubes (including ergodic fields, $C^\infty$-generic fields with isolated periodic orbits, and twisted/KAM tubes with irrational rotation numbers).
- Outside $\mathcal{M}_{\mathrm{sharp}}$, $H_k^{\mathrm{sat}}$ saturates at $\Phi_{\min}^2$ as $|\bar\mu_{1\dots k}| \to \infty$ (finiteness of untruncated $H_k$ for $k \ge 4$ is not proved there), and Theorem D(2) has exponent $1/3$ instead of $1/2$ when the triple cup product is nonzero.
- Outside closed rational homology three-spheres, only ball-contained tuples are included; links with all Milnor invariants vanishing (such as nontrivial boundary links) are not detected.

## Method

We construct $\bar\mu_{1\dots d}$ from scratch using global $U_d(\mathbb{R})$-connections and a multi-tube quotient algebra $\mathcal{R}$ (and $\mathcal{S}_{d-1}$ for $b_1 = 1$), yielding cyclic symmetry, $q^{-(2d-3)}\mathbb{Z}$ rationality, the Magnus-expansion identity, ball-independence, non-splitting, and the $d$-fold Birkhoff ergodic formula. In Theorem C, a positive Riesz-potential majorant $R : L^{3/2} \to L^3$ (explicit Biot–Savart plus Hedberg/Vitali–Marcinkiewicz on $\mathbb{R}^3$ with constant $5$; Levi parametrix for $d^* G$ on closed $\widehat{M}$) lets us perform a single-shot Markov pruning of all tubes before solving the connection recursion with fiberwise primitives (whose transverse derivatives drop out when wedged with $\xi_k$), and discreteness of $\bar\mu_{1\dots d}$ absorbs the inhomogeneous $1 + S$ factor. Theorem D combines a symmetric trilinear formula and triple-cup-product pairing ($d = 3$) with a geodesic-ball dichotomy and multi-tube reduction to $\mathbb{R}^3$ (all $d \ge 2$).

## Files

- `proof.md` — Complete statements, self-contained proofs, scope/limitations, and references.
- `verify.py` — Standalone offline exact-arithmetic script (Python standard library `int` and `fractions.Fraction` only; zero floating-point arithmetic, zero `assert` statements) checking the algebraic, symbolic differential-form, Magnus-expansion, closed-braid, comb-geometry, and explicit-constant steps (19,290 `require()` checks). It does not formalize the analytic proofs.
- `check_output.txt` — Exact output of `verify.py` (verified byte-identical across all four replay commands below on Python 3.13.18).
- `log.md` — Timestamped work log of searches, sources inspected, rejected approaches, and verification runs.
- `issue_draft.md` — Draft Physics Commons submission issue (with placeholders left for the submitter).

## Reproduction

Requires Python 3.11+ (standard library only; tested with Python 3.13.18). From a clean directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each invocation runs in under a few seconds and should match `check_output.txt` byte-for-byte.

## Sources Used

See Section 7 of `proof.md` for full bibliographic details and exact inspection disclosures:
- Arnold and Khesin (1998, 1st ed.), Ch. III: https://www.math.toronto.edu/khesin/papers/3lin.pdf
- Khesin, Misiołek, and Shnirelman (2023), arXiv:2205.01143v2: https://arxiv.org/abs/2205.01143
- Khesin, Peralta-Salas, and Yang (2022), Trans. AMS 375, 909–924: https://www.math.toronto.edu/khesin/papers/helicityTAMS.pdf
- Komendarczyk (2009), arXiv:0808.1533v3: https://arxiv.org/abs/0808.1533
- Komendarczyk (2010), arXiv:0906.3494v2: https://arxiv.org/abs/0906.3494
- Komendarczyk and Volić (2016), arXiv:1309.3361v2: https://arxiv.org/abs/1309.3361
- Komendarczyk and Michaelides (2019), arXiv:1604.03870v3: https://arxiv.org/abs/1604.03870
- Komendarczyk, Koytcheff, and Manin (2025, unrefereed preprint, never used as a premise), arXiv:2509.02883v1: https://arxiv.org/abs/2509.02883
- Enciso, Peralta-Salas, and Torres de Lizaur (2016, abstract only, never used as a premise), arXiv:1602.04745v1: https://arxiv.org/abs/1602.04745
- Kudryavtseva (2016, title/abstract only, never used as a premise), arXiv:1511.03746v2: https://arxiv.org/abs/1511.03746
- Cardona, Chaidez, and Torres de Lizaur (2025, unrefereed preprint, never used as a premise), arXiv:2510.12606v2: https://arxiv.org/abs/2510.12606

Unopened classical works mentioned only via secondary citations in Section 1.4 (not used as premises): Freedman and He (1991, DOI `10.2307/2944336`), Laurence and Stredulinsky (2000, DOIs `10.1016/s0764-4442(00)01598-6` and `10.1063/1.533299`), and Arnold and Khesin (2021, 2nd ed., DOI `10.1007/978-3-030-74278-2`).
