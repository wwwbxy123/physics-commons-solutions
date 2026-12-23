# PC-3374: Sufficient Conditions for Loop-Level Multiparticle Cluster Crossing

**Problem:** [PC-3374](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3374) (PC-003374) — *Domain of validity of loop-level multiparticle cluster crossing*  
**Claim:** `partial result`  
**Official checker:** None (`verification: expert`)

## Overview

We establish four rigorous perturbative results on the on-shell analyticity and sheet matching of the five-factor multiparticle cluster crossing identity of Caron-Huot, Giroux, Hannesdottir, and Mizera (arXiv:2310.12199v1, Sec. 3.5, Eqs. (3.36)–(3.39)) on the upper-half-plane exterior domain $\Omega_{R_*} = \{z \in \mathbb{C} : |z| > R_*,\; \operatorname{Im} z > 0\}$:

1. **Theorem 1 (Six-point scalar triangle, $D = 4$, sharp threshold):** For $A = \{1\}, B = \{2, 6\}, C = \{3\}, D = \{4, 5\}$ with $s_1 = s_{45} > (m_1 + m_3)^2$, $s_2 = s_{26} > (m_2 + m_3)^2$, $m_1, m_2 \ge 0$, and shared-edge mass $m_3 > 0$, the exact Landau point $s_*^- = m_1^2 + m_2^2 - (y_1 y_2 + \sqrt{\lambda_1 \lambda_2}) / (2 m_3^2)$ separates exact validity (discrepancy $0$ for $s_{13}(+R) < s_*^-$) from the discrepancy $+4\pi^2 / \sqrt{\lambda(s_{13}(-R), s_1, s_2)}$ (for $s_*^- < s_{13}(+R) < 0$, including $s_*^+$ when $s_*^+ < 0$). As $m_3 \to 0^+$, $s_*^- \sim -(s_1 - m_1^2)(s_2 - m_2^2)/m_3^2 \to -\infty$, and for $m_1 = m_2 = m_3 = 0$ the discrepancy $+4\pi^2 / (s_{13}(-R)(\zeta - \bar\zeta))$ holds for every $R > R_0$, reproducing Eq. (6.50) of arXiv:2310.12199v1.
2. **Theorem 2 (Full renormalized one-loop, $D = 3, 4$):** For any renormalizable, on-shell renormalized real-scalar QFT with finitely many flavors, real non-derivative couplings ($k \in \{3, 4\}$ in $D = 4$; $k \in \{3, 4, 5, 6\}$ in $D = 3$), and masses $0 < m \le m_{\max} < 2m$ (including massive $\phi^3$, $\phi^4$, and $\phi^3 + \phi^4$ in $D = 4$), when $\min(|A|, |D|) = \min(|B|, |C|) = 1$, $\max(|B|, |C|) \ge 2$, $q^\perp \neq 0$, disjoint nonempty subsets of each non-singleton cluster have distinct $p^+/p^-$, and $s_S \neq (m_f + m_{f'})^2$ for $|S| \ge 2$, the full tree and one-loop amplitude (all diagrams and counterterms) is holomorphic on $\Omega_{R_*}$ for an explicit boost-covariant $R_*$ and extends pointwise continuously to $(R_*, \infty)$ and $(-\infty, -R_*)$, matching the five-factor identity with genuinely active outer cluster cuts and $s/u$-channel cuts in $S^\dagger$.
3. **Theorem 3 (All-loop heavy sector, planar and nonplanar):** For arbitrary $|A|, |B|, |C|, |D| \ge 1$ ($\max(|B|, |C|) \ge 2$) and $P_1^+ P_1^- + P_2^+ P_2^- < 4 m^2$, with explicit loop-independent radius $R_*^{\mathrm{1PI}} = 2 P_1^+ P_2^- / (4 m^2 - P_1^+ P_1^- - P_2^+ P_2^-)$: (a) every UV-finite 1PI scalar Feynman graph ($D \ge 3$, $m_e \ge m > 0$, all $L \ge 1$) is holomorphic on $\Omega_{R_*^{\mathrm{1PI}}}$ and matches $-\widehat{S^\dagger}_G$ in $\mathcal{D}'$; (b) in the $\mathbb{Z}_3$-symmetric super-renormalizable $\phi$–$\chi$ theory ($D = 3, 4$), the complete renormalized $n$-point $\phi$ amplitude at $O(g^n \kappa^{2j})$ (all $j \ge 0$, planar and nonplanar) satisfies the five-factor identity in $\mathcal{D}'$ for $R > \max(R_*^{\mathrm{1PI}}, R_{\mathrm{nf}})$, with active multi-$\chi$ cuts in $S^\dagger$ and trivial outer cluster factors.
4. **Theorem 4 (All-loop planar six-point with active cluster cuts, $D = 3$):** In the 't Hooft planar limit ($O(N^{-2})$) of the equal-mass $U(N)^4$ four-node quiver cubic scalar theory in $D = 3$, for both cyclic orderings $(a, c, b_1, b_2, d_1, d_2)$ (containing the Sec. 6.5 triangle topology) and $(a, b_1, b_2, c, d_1, d_2)$, with $4 m^2 < s_B, s_D < 9 m^2$, $q^\perp \neq 0$, and $R_* = P_1^+ P_2^- / m^2$, the five-factor identity holds at every perturbative order $\lambda^{2k}$ ($k \ge 2$, all $L \ge 0$) in $\mathcal{D}'$ (and pointwise continuously on the spacelike-$\mathcal{Z}$ ray), with $S_{\bar B \leftarrow Z}$, $S_{D \leftarrow Y}$, and $S^\dagger$ all active. Theorem 4 assumes standard perturbative unitarity and cluster decomposition as stated input.

What remains open (all-loop nonplanar equal-mass scattering with active cluster cuts, general one-loop with $\min(|A|, |D|) \ge 2$ or $\min(|B|, |C|) \ge 2$, planar $s_B, s_D \ge 9m^2$ and $D = 4$, massless/unstable spectra, and nonperturbative validity) is listed in Section 6.2 of `proof.md`.

## Methods

- **Theorem 1:** Direct $(u, t)$ Feynman-parameter representation, an exact closed-form antiderivative for the discontinuity, analytic continuation of the two-body cuts via the $s \to \infty$ limit in $\mathbb{C}_-$, and Morera's theorem.
- **Theorem 2:** Transverse-momentum splitting into an inner ball (exact 2D $N$-gon Stokes reduction to 2D bubbles, uniform Cayley-determinant bounds across Types 0–3, and interpolation across any unique $t$-channel pair) and an outer region ($N$-fold radial integration by parts to a continuous antiderivative), combined with a rapidity-separation lemma proving $S^\dagger$ is connected.
- **Theorem 3:** Kirchhoff–Menger–Thomson effective-resistance bound ($\le 1/4$ on 1PI graphs), Hepp-sector integrability, and an exact finite-$\varepsilon$ once-subtracted Källén–Lehmann representation for the pairwise vertex-disjoint one-loop $\chi$ bubbles in $D = 4$.
- **Theorem 4:** Exact Fock-space unitarity identities with the Jordan curve theorem at $O(N^{-2})$, Coleman–Norton DAG exclusion of $+\alpha$-Landau singularities in $4m^2 < s_B, s_D < 9m^2$, and a projective logarithmic Schwinger-parameter contour deformation bounded by polydisk Cauchy estimates.

## Files

- `proof.md` — Complete, self-contained statements and proofs of Theorems 1–4 and all supporting lemmas.
- `verify.py` — Standalone, offline verification script using exact `fractions.Fraction`, `sympy`, and certified `python-flint` (`arb`/`acb`) ball arithmetic (zero floating-point literals, zero `assert` statements).
- `check_output.txt` — Exact stdout from running `verify.py` in a clean directory (byte-identical under `-W error -I -B` and `-W error -I -B -O`).
- `log.md` — UTC-timestamped work and prior-art search log.
- `issue_draft.md` — Draft submission issue for `OpenRSI-Foundation/physics-commons` (not posted).

## Reproduction

Requires Python 3.13 (or compatible 3.10+) with `sympy` (tested: 1.14.0) and `python-flint` (tested: 0.9.0). No network access is used.

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` (and be identical with `-O` added).

## Sources Used

1. S. Caron-Huot, M. Giroux, H. S. Hannesdottir, and S. Mizera, *Crossing beyond scattering amplitudes*, J. High Energy Phys. 04 (2024) 060, arXiv:2310.12199v1, https://arxiv.org/abs/2310.12199 (DOI: `10.1007/JHEP04(2024)060`).
2. M. Correia, M. Giroux, and S. Mizera, *SOFIA: Singularities of Feynman Integrals Automatized*, Comput. Phys. Commun. 320 (2026) 109970, arXiv:2503.16601v2, https://arxiv.org/abs/2503.16601 (DOI: `10.1016/j.cpc.2025.109970`).
3. S. Mizera, *Crossing Symmetry in the Planar Limit*, Phys. Rev. D 104 (2021) 045003, arXiv:2104.12776v1, https://arxiv.org/abs/2104.12776 (DOI: `10.1103/PhysRevD.104.045003`).
4. S. Mizera, *Bounds on Crossing Symmetry*, Phys. Rev. D 103 (2021) L081701, arXiv:2101.08266v2, https://arxiv.org/abs/2101.08266 (DOI: `10.1103/PhysRevD.103.L081701`).
