# PC-2759 — Berg–Haack–Pajer Conjecture for One-Loop String Corrections to Calabi–Yau Kähler Potentials

**Claim:** `partial result`
**Verification type:** `expert` (no official checking program for this problem)
**Canonical problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-2759

---

## Release Contents

- `README.md` — Overview, structure of the partial result, and reproduction instructions.
- `proof.md` — Complete, self-contained, convention-pinned derivations of Theorems 1–3, Propositions 2.1, 2.2, and 3.4, two explicit smooth Calabi–Yau orientifold realizations (resolved $T^6/\mathbb{Z}_3/I_6$ and the smooth K3-fibred orientifold $\mathbb{P}^4_{[1,1,2,2,6]}[12]/(z_5 \mapsto -z_5)$), toroidal orbifold worldsheet matching ($T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ and $T^6/\mathbb{Z}_6'$), and open limitations.
- `verify.py` — Standalone offline exact symbolic and 50-digit certified-interval verification script (`fractions.Fraction`, `sympy`, `python-flint`; zero uncertified floats, zero `assert` statements, strict `type(cond) is bool` guards).
- `check_output.txt` — Exact deterministic output captured from clean-environment single-threaded replays of `verify.py`.
- `log.md` — Chronological UTC research, literature, errata, prior-art, and verification audit log.
- `issue_draft.md` — Ready-to-review draft submission with explicit placeholders and unchecked consent checkboxes.

---

## Summary of Main Results

1. **General-$\mathrm{CY}_3$ one-loop Kähler-integrability and Lie-derivative decomposition (Theorem 1):** Exact linear PDEs and Lie-derivative identity $\Delta G^\tau_{AB} = \frac{1}{4}\partial_A\partial_B\delta K + \mathcal{L}_{\delta\tau} G^{(0)}_{AB}$ generalizing Haack–Kang (arXiv:1805.00817) to arbitrary intersection rings $\kappa_{ijk}$, separating genuine Kähler corrections from pure coordinate redefinitions (e.g. Grimm–Keitel–Savelli–Weissenbacher, arXiv:1312.1376).
2. **Worldsheet-to-Einstein scaling law, adjunction linearity, and smooth O7-disjointness (Theorem 2, Propositions 2.1–2.2):** Exact scaling $\delta K \sim g_s^{\frac{1}{2}-\chi_{\mathrm{ws}}+\frac{d_v}{2}} F_{d_v}(t;U,\bar U)/\mathcal{V}$, proof that localized one-loop $R_8^2$ and $R_6$ integrals are strictly linear in $t^k$ on every smooth Calabi–Yau threefold, and proof that distinct O7-planes never intersect on a smooth Calabi–Yau threefold, establishing the local-tadpole/winding dichotomy and complete inventory of same-order terms at $d_v \in \{+1, 0, -1\}$.
3. **Logarithmic extended no-scale structure, translation identity, multi-modulus $\delta V_2$, $(S, U)$ decoupling, and curvature separation (Theorem 3, Proposition 3.4):** Exact logarithmic ENSS operator showing ENSS breakdown at $p=1$ and reproducing $\ln\tau_f - \tfrac{3}{2}$ at $p=2$ (arXiv:2608.00376), exact translation identity restoring nonzero off-diagonal cross-terms $2 C_a C_b H^{(0)}_{ab}$ and two-loop sensitivity in $\delta V_2$, exact $(S, U)$ perfect-square decoupling at $p=1$, and $\mathcal{O}(\epsilon^1)$ mixed sectional curvature separation.
4. **Two explicit smooth orientifolds and orbifold benchmarks (Sections 6–8):** Complete topological, Kähler-cone, metric, ENSS, $\delta V_2$, MPS/GKSW, and winding-genus calculations on Model A ($\widetilde{T^6/\mathbb{Z}_3}/I_6$) and Model B ($\mathbb{P}^4_{[1,1,2,2,6]}[12]/(z_5 \mapsto -z_5)$), exact matching to $T^6/(\mathbb{Z}_2\times\mathbb{Z}_2)$ and $T^6/\mathbb{Z}_6'$ worldsheet results, and toric Mori-cone audit of Lüst–Reffert–Scheidegger–Stieberger (arXiv:hep-th/0609014, App. D.1).

---

## Reproducing the Verification

Run `verify.py` offline in a clean single-threaded Python 3.13 environment with `sympy` and `python-flint` installed:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte with 0 bytes on `stderr`.
