# PC-8801: Electric-Charge and Baryon-Number Sum Rules for Ordinary-Hadron Quark Fragmentation

- **Problem:** PC-8801 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-8801)
- **Claim:** `partial result`
- **Checker:** no checking program for this problem

## Summary of Result

We analyze the ordinary-hadron first Mellin moments $M_i^{\mathcal{C}}(\mu) = \lim_{z_{\min}\to 0^+} \sum_{h\in\mathcal{H}} \mathcal{C}_h \int_{z_{\min}}^1 dz\, D_i^h(z,\mu)$ and deficits $\Delta_i^{\mathcal{C}}(\mu) = \mathcal{C}_i - M_i^{\mathcal{C}}(\mu)$ for conserved additive $C$-odd charges $\mathcal{C} = \sum_a c_a F_a$, specializing to electric charge $Q$ and baryon number $B$. In general, $M_i^Q(\mu) \neq Q_i$ and $M_i^B(\mu) \neq B_i$:

1. **Operator decomposition and distributional DGLAP (Section 2).** Under explicit defect-sector completeness hypotheses (H1)–(H2) for a timelike-regulated Wilson line of rapidity $Y$, the two limits $z_{\min}\to 0^+$ and $Y\to\infty$ need not commute: the collinear deficit splits as $\Delta_i^{\mathcal{C}} = \Delta_{i,\mathcal{B}}^{\mathcal{C}} + \Delta_{i,\mathcal{H},W}^{\mathcal{C}}$, separating the Wilson-line-bound defect charge from ordinary hadrons shifted to $z=0$. We also prove species-dependent cutoff and $C$-symmetric decay invariance, exact $C$-parity non-cancellation in valence FFs ($D_i^h - D_{\bar i}^h$ doubles $\Delta_i^{\mathcal{C}}$), and that a literal $\delta_0$ is an exact fixed point of $C$-odd DGLAP whereas the single-species ansatz $d_{q_i}^b = c_{i,b}\delta_0$, $d_g^b = 0$ fails LO singlet DGLAP at rate $\frac{2}{3} n_f a_s \delta_0 \neq 0$.
2. **Renormalization, DGLAP evolution, and scheme dependence (Section 3).** We verify $\gamma_{\mathrm{ns}}^{T,(k)-}(1) = \gamma_{\mathrm{ns}}^{T,(k)s}(1) = 0$ through NNLO (including all six color structures of $\gamma_{\mathrm{ns}}^{(2)-}(1)$ and a direct $x$-space proof that $\int_0^1 P_{\mathrm{ns}}^{(2)s}(x)\, dx = 0$ while $\gamma_{\mathrm{ns}}^{(2)s}(3) = \frac{1025}{324} n_f \neq 0$ in QCD, proving three-loop mixing of individual valence FFs) and at N3LO via reciprocity, plus an all-orders reciprocity fixed-point lemma and the planar small-$z$ double-log $J_1$ vs. $I_1$ result. Using a Lévy-subordinator plus bounded-$L^1$ construction, we prove exact $\mu$-invariance of $M_i^{\mathcal{C}}(\mu)$ on all $L^1_{\mathrm{loc}}((0,1])$ functions with finite improper integral, a sharp $\mu\to\infty$ vs. $z_{\min}(\mu)\to 0^+$ transition at $c_* = C_F(4\zeta_2 - \frac{5}{2})/\beta_0$ at every fixed order $\mathrm{N}^L\mathrm{LO}$, a contrast with the $N=2$ momentum deficit, an $L^1$ counterexample to pointwise $\mu\, d/d\mu$ commutation, exact scheme-transformation formulas (illustrated by the $F_A$-scheme at NNLO and normalized $F_T$-scheme at NLO), and VFNS continuity across heavy-quark thresholds.
3. **Symmetry, Pauli–Gürsey dichotomy, and triality lattice bounds (Section 4).** Under inclusive-source factorization on a supercritical cutoff (H5) plus eikonal flavor-blindness (H5'), $J_{ij}^\mu$ yields flavor-independent $\Delta_i^{\mathcal{C}} = \Delta^{\mathcal{C}}$ without $SU(N_f)$ symmetry, the two-line dipole has $d\langle\mathcal{C}\rangle/dy \equiv 0$ by $C\cdot R_\pi$ and boost invariance (even at $\theta_{\mathrm{QCD}}\neq 0$), and a baryonic source gives $\Delta^{\mathcal{C}} = \frac{1}{N_c}\mathcal{C}_{\mathrm{soft}}^{(\mathcal{O}_B)}$. For self-conjugate quark representations ($SU(2)_c$, $Sp(2k)$, $SO(N_c)$), an exact anomaly-free per-flavor Pauli–Gürsey symmetry yields $d_{ia} = \alpha_i\delta_{ia}$ and $\Delta_i^Q = \Delta_i^B = 0$ under universality, showing that a nonzero universal deficit requires a complex representation ($N_c \ge 3$ for $SU(N_c)$). We classify exact $S_{N_f}$ and $SU(2)_I$ constraints (showing $\Delta^Q|_{\Delta^B=0} = \frac{r_s(1-r_s)}{3(2+r_s)(1+2r_s)} \neq 0$ for spin-$0$ flavor-antisymmetric antidiquarks) and prove sharp $N_c$-ality affine-lattice lower bounds (e.g. $\operatorname{Var}(B_D) \ge 2/9$, $\operatorname{Var}(Q_D) \ge 2/9$, $\mathbb{E}[|B_D|], \mathbb{E}[|Q_D|] \ge 4/9$, $\sum_a \operatorname{Var}(N_a) \ge 4/3$ for $N_c=3, N_f\ge 2$) together with simultaneous-attainment witnesses.
4. **Exact models (Sections 5–6).** We solve the $(1+1)$D massless $N_f$-flavor Schwinger model both in DLCQ and in the continuum with a timelike Wilson line ($M_B^{(N_f)} = \frac{\pi}{4N_f} m_S$, $\int z D_q^\Sigma(dz;\Omega) = 1 - \frac{\pi m_S}{4\Omega} \to 1$, $D_q^\Sigma \to 1/z$ via an elementary Buchstab-function proof, $\Delta_q^Q = Q_1$, $\Delta_q^B = 1$). We also give a self-contained Markov-renewal proof for general confining recursive cascades, separating rank, remnant-momentum (Order 1), and hadron-$z_{\min}$ (Order 2) deficits, proving that the two-state $\{q,\bar d\}$ cascade can yield $M_q^B < 0$ or $M_q^B > 1$ (explicit polynomial $D_q^B(z) = -\frac{3}{2}z(1-z^2)$ with $M_q^B = -3/8$, and image $\mathbb{R}$ in the left-right-symmetric AGS/Lund family), and exhibiting arithmetic-kernel oscillation counterexamples.

Because 4D QCD confinement, hypotheses (H1)–(H6), all-orders non-reciprocity $N=1$ vanishing, and the exact numerical values of $\Delta^Q, \Delta^B$ at physical quark masses remain open, the claim is strictly a partial result.

## Contents

- `proof.md` — Complete self-contained derivations, explicit hypothesis list (H1)–(H6), literature comparisons/corrections, and verified references.
- `verify.py` — Standalone offline verification script using only Python standard library (`fractions`, `functools`, `sys`) and `python-flint` (`arb`, `acb`, `ctx`); zero user-level floating-point arithmetic, zero assertions, zero I/O.
- `check_output.txt` — Exact output of `verify.py`, verified byte-identical across six clean-directory replays.
- `log.md` — Chronological UTC work log and complete list of software and CLI tools used.
- `issue_draft.md` — Ready-to-review draft solution issue (not posted).

## Reproduction

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  PYTHONHASHSEED=11 python3 -W error -I -B verify.py
```

The same output is produced under `-W error -I -B -O` and `-W error -B -s -P -O` for `PYTHONHASHSEED=11` and `22` (tested with Python 3.13.18 and `python-flint` 0.9.0; completes in a few seconds on 1 thread with under 1.5 GB RAM).

## Sources Used

All sources were directly opened and verified (Crossref `filter=updates:` returned 0 for every journal/book-chapter DOI on 2026-12-24; full details and publisher-vs-preprint PDF disclosures are in `proof.md` Section 8):
- Collins and Rogers, Phys. Rev. D 109, 016006 (2024): https://doi.org/10.1103/PhysRevD.109.016006 (arXiv: https://arxiv.org/abs/2309.03346)
- Ke et al., arXiv:2608.19708v1 (2026, unrefereed, no journal DOI): https://arxiv.org/abs/2608.19708
- Xing, arXiv:2610.25607v1 (2026, encyclopedia chapter): https://doi.org/10.1016/B978-0-443-26598-3.00041-9 (arXiv: https://arxiv.org/abs/2610.25607)
- Kotlorz and Teryaev, Phys. Rev. C 112, 035204 (2025): https://doi.org/10.1103/5q6n-9ll7 (arXiv: https://arxiv.org/abs/2502.00733)
- Brodsky and Weiss, Phys. Rev. D 16, 2325 (1977): https://doi.org/10.1103/PhysRevD.16.2325
- Lee and Moult, arXiv:2609.13366v1 (2026, unrefereed, no journal DOI): https://arxiv.org/abs/2609.13366
- Chen et al., arXiv:2612.27339v1 (2026, unrefereed, no journal DOI; cited in passing): https://arxiv.org/abs/2612.27339
- Riembau and Son, Phys. Rev. D 111, 014004 (2025): https://doi.org/10.1103/PhysRevD.111.014004
- Moch, Vermaseren, and Vogt, Nucl. Phys. B 688, 101 (2004): https://doi.org/10.1016/j.nuclphysb.2004.03.030
- Mitov, Moch, and Vogt, Phys. Lett. B 638, 61 (2006): https://doi.org/10.1016/j.physletb.2006.05.005
- Chen, Yang, Zhu, and Zhu, Chin. Phys. C 45, 043101 (2021): https://doi.org/10.1088/1674-1137/abde2d
- Gehrmann, von Manteuffel, Sotnikov, and Yang, Phys. Rev. Lett. 137, 211901 (2026): https://doi.org/10.1103/sgtd-c4zg
- Moch and Vogt, JHEP 09 (2026) 227: https://doi.org/10.1007/JHEP09(2026)227
- Rijken and van Neerven, Phys. Lett. B 392, 207 (1997): https://doi.org/10.1016/S0370-2693(96)01529-8
- Meissner, Metz, and Pitonyak, Phys. Lett. B 690, 296 (2010): https://doi.org/10.1016/j.physletb.2010.05.037
- Grieninger and Zahed, Phys. Rev. D 110, 116009 (2024): https://doi.org/10.1103/PhysRevD.110.116009
- Jia, Mo, and Xiong, Eur. Phys. J. C 83, 1169 (2023): https://doi.org/10.1140/epjc/s10052-023-12242-y
