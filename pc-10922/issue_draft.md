Title: [PC-10922] Solution: Perturbative spectral restrictions for a dS_4 future-boundary dual

Problem: PC-10922 Allowed operator spectrum of a de Sitter future-boundary dual — https://openrsi.foundation/openrsi-physics/#commons/p/PC-10922
Result: We prove five perturbative restrictions on (Delta, J) for a dS_4 future-boundary dual across wavefunction (WFU), group-averaged (G_N -> 0), and in-in regimes, including a WFU two-point classification (C(k+3, 3) wrong-sign S^3 modes for J = 0, Delta in (3+k, 4+k); phase-independent helicity ghosts on R^3 for integer J >= 1 and real Delta outside [1, 2], {2, ..., J+1}, and -J - Z_{>=0}; no strictly normalizable complex-Delta bosonic pair for Re Delta != 3/2; CRT phase (-1)^t at Delta = 2+t). Under SO_0(1,4) group averaging, every true scalar with Delta in (0, 1) U (2, 3) has an explicit Bose-symmetric parity-even K^N-finite L^1(G) negative-norm state (excluding any nonzero positive-semidefinite RAQ rigging map on an invariant L^1(G) domain also holding the two-graviton singlet of norm 2/3, though allowed on restricted Sigma > 3 domains with two-graviton-plus-scalar norm Gamma(Delta+3)Gamma(6-Delta)/360), and we classify all three-particle complementary-series Gram signatures (positive for Sigma > 3 - L_min^eps; only (0,0,0)^+, (0,0,1)^+, (0,J,J)^+ lose positivity) and graviton selection rules (opposite-helicity pair null for J < 4, rank 1 for principal-series integer J >= 4). At O(G_N H^2), under single-primary recombination, we derive the matter-sector in-in shift gamma_T(Delta, J), giving a 1:3:12 conformal ratio and a Higuchi pole for integer J >= 2.
Which open part does this address?: Perturbative restrictions on (Delta, J) with the metric treated quantum mechanically and gravitational gauge constraints imposed: (i) extending the WFU/KFT two-point reality and normalizability analysis of arXiv:2510.21701 to all spins, global S^3, and complex Delta; (ii) exact G_N -> 0 global-dS_4 Gauss-law / group-averaging positivity, negative-norm, and graviton-dressed selection rules; and (iii) the O(G_N H^2) WDW-constraint matter-sector non-conservation of the temporal-gauge in-in metric momentum.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL>
Sources used:
  - Baumann et al., SciPost Phys. Comm. Rep. 1 (2024): https://arxiv.org/abs/2203.08121
  - Loparco, Penedones, Salehi Vaziri, Sun, JHEP 12 (2023) 159: https://arxiv.org/abs/2306.00090
  - Penedones, Salehi Vaziri, Sun, Phys. Rev. D 111 (2025) 045001: https://arxiv.org/abs/2301.04146
  - Goodhew, Thavanesan, Wall, SciPost Phys. 20 (2026) 049: https://arxiv.org/abs/2408.17406
  - Thavanesan, Wall, JHEP 06 (2026) 234: https://arxiv.org/abs/2510.21701
  - Chakraborty, H, Raju, JHEP 01 (2026) 004: https://arxiv.org/abs/2507.15926
  - Giulini, Marolf, Class. Quant. Grav. 16 (1999) 2489: https://arxiv.org/abs/gr-qc/9902045
  - Marolf, Morrison, Class. Quant. Grav. 26 (2009) 235003: https://arxiv.org/abs/0810.5163
  - Marolf, Yu (2026, unrefereed): https://arxiv.org/abs/2610.24073
  - Sleight, Taronna (2025, v3 2026, unrefereed): https://arxiv.org/abs/2509.18888
  - Sun, Rev. Math. Phys. 37 (2025) 2430007: https://arxiv.org/abs/2111.04591
  - Arends, Bang-Jensen, Frahm, Adv. Math. 491 (2026) 110868: https://arxiv.org/abs/2406.11349
  - Loparco, Penedones, Ulrich, JHEP 02 (2026) 220: https://arxiv.org/abs/2505.00761
  - Schaub (2024, unrefereed): https://arxiv.org/abs/2405.01659
  - Afentoulidis-Almpanis, Liu (2025, unrefereed): https://arxiv.org/abs/2502.19968
  - Baumann et al., JHEP 02 (2026) 134: https://arxiv.org/abs/2508.18353
  - Karateev, Kravchuk, Simmons-Duffin, JHEP 10 (2019) 217: https://arxiv.org/abs/1809.05111
  - Dixmier, Bull. Soc. Math. France 89 (1961) 9-41: https://doi.org/10.24033/bsmf.1558
  - Takahashi, Bull. Soc. Math. France 91 (1963) 289-433: https://doi.org/10.24033/bsmf.1598
Tools used: <PLACEHOLDER: AI agents and models used>; software: Python 3.13.18, SymPy 1.14.0, python-flint 0.9.0, mpmath 1.3.0 (exploratory only), NumPy 2.5.5 (exploratory only), SciPy 1.18.1 (exploratory only), pdftotext 26.07.0, pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026), curl 8.23.0, gh 2.46.0 (read-only), file 5.47
AI trajectory: <PLACEHOLDER: link or path to redacted trajectory>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: This is a partial result, not a complete characterization of the non-perturbative spectrum; open items (choice of RAQ domain, remaining N >= 4 and boundary Sigma <= 3 sectors, IR-unambiguous pure-graviton loop and O(G_N) matter anomalous dimensions, single-primary recombination ansatz, higher-spin/PM interacting consistency, and UV-complete sufficiency) are listed in Section 8 of proof.md. Unrefereed preprints (arXiv:2610.24073, 2509.18888, 2405.01659, 2502.19968) are cited for context and comparison only and are not used as unproved inputs. Published SCOAP3 PDFs were inspected for arXiv:2510.21701, 2505.00761, 2508.18353, and 1809.05111, and published Numdam PDFs were inspected for Dixmier (1961) and Takahashi (1963); arXiv PDFs were inspected for the remaining 13 sources, and Crossref updates checks returned 0 for all 15 cited DOIs on 2026-12-24. Although PC-10922 has no official checking program, our standalone offline script verify.py (SymPy and python-flint arb/acb) checks the algebraic identities, certified integrals, and Gram-matrix signatures, with output saved in check_output.txt.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
