Title: [PC-8801] Solution: Operator decomposition, DGLAP evolution, scheme dependence, symmetry dichotomies, and exact models for ordinary-hadron quark fragmentation sum rules

Problem: PC-8801 Electric-charge and baryon-number sum rules for ordinary-hadron quark fragmentation (https://openrsi.foundation/openrsi-physics/#commons/p/PC-8801)
Result: In general, M_i^Q(mu) and M_i^B(mu) do not equal Q_i and B_i: under a scheme change D' = U * D from MS-bar, both shift and run whenever u^-(mu) != 1 or u^s(mu) != 0 (e.g. F_A- and normalized F_T-schemes), while in MS-bar M_i^C = C_i - Delta_i^C stays invariant under finite forward DGLAP evolution (verified through NNLO, with P_ns^(2)s vanishing at N=1 in x-space, and at N3LO via reciprocity), has a sharp cutoff transition at c_* = C_F(4 zeta_2 - 5/2)/beta_0, and is continuous across heavy-quark thresholds. Under explicit 4D axioms (H1)-(H6), Delta_i^C splits into the defect charge plus an ordinary-hadron z=0 atom, obeys flavor independence and a baryonic soft-junction identity, vanishes (Delta_i^Q = Delta_i^B = 0) for self-conjugate representations (SU(2)_c, Sp(2k), SO(N_c)) by Pauli-Gursey symmetry, and satisfies all-cloud S_{N_f}/SU(2)_I relations (with Delta^Q != 0 at Delta^B = 0 for correlated antidiquarks) and sharp N_c-ality variance/L^1 bounds with zero-mean witnesses; we also refute three claims in Kotlorz and Teryaev (2025). Unconditionally, we solve the 1+1D massless N_f-flavor Schwinger model (DLCQ and continuum timelike Wilson line) and prove a Markov-renewal cascade theorem where M_q^B spans all of R in the {q, dbar} AGS/Lund family (M_q^B = -3/8 for D_q^B(z) = -(3/2)z(1-z^2)).
Which open part does this address?: Whole problem (partial result; exact operator/cutoff, RG, scheme, symmetry, triality, and exact-model resolution of both sum rules; 4D QCD confinement, axioms (H1)-(H6), and the numerical values of Delta^Q and Delta^B at physical quark masses remain open).
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, log.md, and issue_draft.md>
Sources used:
- https://doi.org/10.1103/PhysRevD.109.016006 (Collins and Rogers, Phys. Rev. D 109, 016006, 2024; https://arxiv.org/abs/2309.03346)
- https://arxiv.org/abs/2608.19708 (Ke et al., 2026, unrefereed preprint, no journal DOI)
- https://doi.org/10.1016/B978-0-443-26598-3.00041-9 (Xing, 2026, encyclopedia chapter; https://arxiv.org/abs/2610.25607)
- https://doi.org/10.1103/5q6n-9ll7 (Kotlorz and Teryaev, Phys. Rev. C 112, 035204, 2025; https://arxiv.org/abs/2502.00733)
- https://doi.org/10.1103/PhysRevD.16.2325 (Brodsky and Weiss, Phys. Rev. D 16, 2325, 1977)
- https://arxiv.org/abs/2609.13366 (Lee and Moult, 2026, unrefereed preprint, no journal DOI)
- https://arxiv.org/abs/2612.27339 (Chen et al., 2026, unrefereed preprint, no journal DOI; cited in passing)
- https://doi.org/10.1103/PhysRevD.111.014004 (Riembau and Son, Phys. Rev. D 111, 014004, 2025)
- https://doi.org/10.1016/j.nuclphysb.2004.03.030 (Moch, Vermaseren, and Vogt, Nucl. Phys. B 688, 101, 2004)
- https://doi.org/10.1016/j.physletb.2006.05.005 (Mitov, Moch, and Vogt, Phys. Lett. B 638, 61, 2006)
- https://doi.org/10.1088/1674-1137/abde2d (Chen, Yang, Zhu, and Zhu, Chin. Phys. C 45, 043101, 2021)
- https://doi.org/10.1103/sgtd-c4zg (Gehrmann, von Manteuffel, Sotnikov, and Yang, Phys. Rev. Lett. 137, 211901, 2026)
- https://doi.org/10.1007/JHEP09(2026)227 (Moch and Vogt, JHEP 09, 2026, 227)
- https://doi.org/10.1016/S0370-2693(96)01529-8 (Rijken and van Neerven, Phys. Lett. B 392, 207, 1997)
- https://doi.org/10.1016/j.physletb.2010.05.037 (Meissner, Metz, and Pitonyak, Phys. Lett. B 690, 296, 2010)
- https://doi.org/10.1103/PhysRevD.110.116009 (Grieninger and Zahed, Phys. Rev. D 110, 116009, 2024)
- https://doi.org/10.1140/epjc/s10052-023-12242-y (Jia, Mo, and Xiong, Eur. Phys. J. C 83, 1169, 2023)
Tools used: <PLACEHOLDER: AI agents and models used>; verification script verify.py uses Python 3.13.18 standard library (fractions, functools, sys) and python-flint 0.9.0 (arb, acb); exploratory checks (not imported by verify.py) also used SymPy 1.14.0 and mpmath 1.3.0 (NumPy 2.5.5 and SciPy 1.18.1 were imported only in the initial environment version check and were not used in computations or by verify.py); CLI utilities used during literature inspection and checks included curl 8.23.0, gh 2.46.0 (read-only), pdfinfo 26.07.0, pdftotext 26.07.0, and pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026).
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or 'not applicable' for manual work>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: The standalone offline verification script verify.py passes 3,995 deterministic exact and ball-arithmetic checks (this is our own verifier, not an official problem checking program; Checker verdict remains no checking program for this problem). No unrefereed preprint is used as an unconditional premise. Every cited DOI was checked via Crossref filter=updates on 2026-12-24 (0 updates returned). Publisher-vs-preprint PDF disclosures and exact distinctions between unconditional and conditional 4D theorems are recorded in proof.md. The N3LO timelike vanishing uses the four-loop reciprocity relation of Mitov, Moch, and Vogt (2006) Eq. (20) alongside Gehrmann et al. (2026) and Moch and Vogt (2026).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
