# PC-2759 — Berg–Haack–Pajer Conjecture for One-Loop String Corrections to Calabi–Yau Kähler Potentials

**Claim:** `partial result`
**Verification type:** `expert` (no official checking program for this problem)
**Canonical problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2759

---

## Scope and Release Contents

This package presents a partial result on `PC-2759`. It does **not** perform a new smooth Calabi–Yau worldsheet string-amplitude calculation and does **not** determine the smooth-orientifold one-loop or companion Wilson coefficients (all of which remain undetermined in Models A and B). While Kim (arXiv:2302.12117v7, arXiv:2305.08263v4) computes the string one-loop 4D Einstein–Hilbert term $\delta E$ and 4D dilaton kinetic term on general smooth Calabi–Yau orientifolds in the small-warping, local-tadpole, fluxless limit, the Kähler-moduli kinetic terms, chiral-coordinate shifts, and explicit open-string new supersymmetric index evaluations remain open. Theorem 2 derives the scaling exponents by four-dimensional Weyl rescaling and power counting of an assumed string-frame action, and the smooth-orientifold brane/operator statements are conditional on the explicit assumptions (A1)–(A8) listed in `proof.md` Section 1.2.

- `README.md` — Scope summary, overview of proved vs. conditional results, key sources, and reproduction instructions.
- `proof.md` — Self-contained, convention-pinned derivations of Theorems 1–3, Corollaries 1.1–1.2, and Propositions 2.1, 2.2, and 3.4; explicit proved-vs-assumed inventory (Section 1.2); explicit comparison with Cicoli–Conlon–Quevedo (arXiv:0708.1873v4), Cicoli–Muia–Shukla (arXiv:1611.04612v2), Cicoli et al. (arXiv:1709.01518v3), Gao–Hebecker–Schreyer–Venken (arXiv:2204.06009v3), and Kim (arXiv:2302.12117v7, arXiv:2305.08263v4) (Section 1.3); per-result prior-art classification table (Section 1.4); explicit geometric data and conditional EFT evaluations on Model A ($\widetilde{T^6/\mathbb{Z}_3}/I_6$) and Model B ($\mathbb{P}^4_{[1,1,2,2,6]}[12]/(z_5 \mapsto -z_5)$); toroidal-orbifold checks and a toric audit of arXiv:hep-th/0609014v2 App. D.1; and open limitations.
- `verify.py` — Standalone offline symbolic and 50-digit certified-interval verification script (`fractions.Fraction`, `sympy`, `python-flint`; zero uncertified floats, zero `assert` statements, strict `type(cond) is bool` guards; 231 exact boolean checks). This is an author-supplied verifier, not an official problem checker.
- `check_output.txt` — Exact deterministic output captured from clean-environment single-threaded replays of `verify.py`.
- `log.md` — Chronological UTC research, literature, errata, revision, and verification log.
- `issue_draft.md` — Ready-to-review draft submission with 4 explicit placeholders and 2 unchecked consent checkboxes.

---

## Summary of Results and Relation to Prior Art

See `proof.md` Sections 1.2–1.4 for the full proved-vs-assumed list, the detailed comparison with arXiv:0708.1873v4, arXiv:1611.04612v2, arXiv:1709.01518v3, arXiv:2204.06009v3, arXiv:2302.12117v7, and arXiv:2305.08263v4, and the per-result classification table.

1. **General-$\mathrm{CY}_3$ one-loop Kähler-integrability and Lie-derivative form (Theorem 1, Corollaries 1.1–1.2; generalization/refinement of arXiv:1805.00817v2, conditional on (A1)):** Retains an arbitrary non-degenerate $G^{(0)}_{AB} = \frac{1}{4}\partial_A\partial_B K^{(0)}$ in the coupled linear PDEs and Lie-derivative decomposition $\Delta G^\tau_{AB} = \frac{1}{4}\partial_A\partial_B\delta K + \mathcal{L}_{\delta\tau} G^{(0)}_{AB}$, checks the pure coordinate-redefinition shift of Grimm–Keitel–Savelli–Weissenbacher (arXiv:1312.1376v1), and verifies reduction to the diagonal three-torus equations of Haack–Kang (arXiv:1805.00817v2).
2. **Conditional Weyl-rescaling power counting and smooth-$\mathrm{CY}_3$ geometric lemmas (Theorem 2, Propositions 2.1–2.2; restatements of known/textbook results plus conditional synthesis under (A2)–(A6)):** Repackages standard Weyl-rescaling power counting (arXiv:hep-th/0507131v3, arXiv:0704.0737v2, arXiv:0708.1873v4, arXiv:2204.06009v3, arXiv:1909.10525v2) as $\delta K \sim g_s^{\frac{1}{2}-\chi_{\mathrm{ws}}+\frac{d_v}{2}} F_{d_v}(t;U,\bar U)/\mathcal{V}$. Records standard adjunction linearity for the $R_4 R_{D_a}$ and $R_6$ integrals (applicable to candidate localized operators only under (A4)) and smooth holomorphic O3/O7 fixed-locus disjointness plus the intersection-curve genus formula. Both the "only if" and "if" directions of the local-tadpole / intersection-winding alternative depend on the assumed winding selection rule (A5) and do not exclude general $d_v = -1$ KK Casimir, $R_8^4$, or warping terms (arXiv:2204.06009v3).
3. **Extended no-scale, multi-modulus $\delta V_2$, $(S, U)$ decoupling, and curvature criteria (Theorem 3, Proposition 3.4; conditional on (A8)):** Restates the multi-modulus linearized ENSS operator and degree-$(-2)$ (in $t^i$) cancellation of arXiv:0708.1873v4, evaluates it in closed form on $f_{-p}(\tau) + g_{-p}(\tau)\ln h_q(\tau)$ (matching arXiv:1909.10525v2 Eq. (2.4) at $p=3/2$ and arXiv:2608.00376v3 Eq. (3.3) at $p=2$), derives via the translation identity $K_0(\tau - \epsilon C)$ the full quadratic double sum $C_a C_b H^{(0)}_{ab}$ (including the off-diagonal cross-terms already established in arXiv:1611.04612v2 Eq. (2.8) and arXiv:1709.01518v3 Eq. (A.33), whereas arXiv:0708.1873v4 Eq. (4.31) and arXiv:2204.06009v3 Eq. (5.3) write only the diagonal sum) together with explicit $\delta K^{(2)}_{(-2)}$ sensitivity, gives the exact $\mathcal{O}(\epsilon^2)$ $(S, U)$ expansion with complex shifts $\delta Z^a$ (decoupling at $p=1$, refining arXiv:0704.0737v2 App. F.1), and proves the $\mathcal{O}(\epsilon^1)$ mixed-curvature identity $R^{(1)}_{i\bar\jmath a\bar b} = -\frac{1}{4}(\partial_a\partial_{\bar b} C_m) K^{(0)}_{mij}$.
4. **Explicit smooth-orientifold data and orbifold benchmarks (Sections 6–8):** Computes exact topological, volume, and tree-level Hessian data plus conditional EFT evaluations on Model A ($\widetilde{T^6/\mathbb{Z}_3}/I_6$, 5-modulus diagonal even slice; local $\mathrm{SO}(8)$ topological $(\text{odd}, \text{odd})$ input $\chi + \chi_f = 72 + 24 = 96$ to arXiv:2302.12117v7 and arXiv:2305.08263v4; $C_0, C_i, c_{\mathrm{Cas}}, c_{\log}$ undetermined; singular-orbifold $\delta E$ of arXiv:1511.03957v2 Eq. (84) certified numerically) and Model B ($\mathbb{P}^4_{[1,1,2,2,6]}[12]/(z_5 \mapsto -z_5)$, extending arXiv:0708.1873v4 Sec. 3.2.3 with $\chi(Y_4) = 19728$, Regime B1 local $\mathrm{SO}(8)$ input $\chi + \chi_f = -252 + 264 = 12$ to arXiv:2302.12117v7 and arXiv:2305.08263v4, smooth-Weierstrass $\chi_{\mathrm{eff}} = -36$ and $\chi_b = (-540, -1080)$, conditional $R_8^2$ ratio $(1, 2)$ and Eq. (16) cross-term, curvature witnesses, and split-D7 genera $g = 2, 5, 109$; $c_0(U, \bar U)$, $C_{\mathrm{W},q}(U, \bar U)$, and $C_1, C_2, C_3, C_4$ undetermined). Section 8 checks $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ and $T^6/\mathbb{Z}_6'$ (simultaneous 6D T-duality) and records a toric Mori-cone and Lefschetz audit of arXiv:hep-th/0609014v2 App. D.1.

All 24 cited references in `proof.md` Section 10 are peer-reviewed journal articles, opened via their public arXiv PDF versions only (listed with exact `vN` tags and DOIs).

---

## Reproducing the Verification

Run `verify.py` offline in a clean single-threaded Python 3.13 environment with `sympy` (1.14.0) and `python-flint` (0.9.0) installed (typical runtime about 24–30 s on one core):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with 0 bytes on `stderr`.
