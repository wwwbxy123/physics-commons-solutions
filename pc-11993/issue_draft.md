Title: [PC-11993] Solution: Sharp 5-point local constructions and 6-point KLT/BCJ no-gos for 4D uniform-mass spin-1 double copy (partial result)

Problem: PC-11993 A local double copy for intrinsically four-dimensional massive gravity (https://openrsi.foundation/openrsi-physics/#commons/p/PC-11993)

Result: For 4D uniform-mass adjoint (KK-satisfying) massive spin-1 theories, we prove a sharp threshold between n = 5 and n = 6 and an exact 5-point decomposition of the massive Yang-Mills (mYM) double copy: M_5^{mYM x mYM} = M_5^{local} + (m^2/2) (y_4^L)^T G_4^{-1} y_4^R, where M_5^{local} is local, S_5-invariant, two-derivative, factorizes on all 10 poles, scales as O(m^{-6}) (Lambda_3) for all 9^5 states, and has h_0^5 limit (32/(9 sqrt(6))) det(G_4)/m^6. At n = 4 no nonzero cubic (g_1, g_2, g_3) allows a rank-1 BCJ relation; at n = 5 no 5-pt KK contact term (or dim-4 quartic shift) cancels mYM's spurious pole under m_5^{-1}, and any gapped on-shell KLT kernel S_5 forces S_4^{sym}[0,0] = S_4^{sym}[0,1] = 0 at s = 0 (excluding m_4^{-1}; unique deg-5 S_4^{(f)}), while an explicit deg-3 S_5-equivariant K_15 over (1/12) Z yields both a local mYM + (4,5)-pt EFT with exact BCJ numerators and a universal symmetric polynomial KLT kernel (deg 8 at n = 4, deg 12 at n = 5). At n = 6, on D_123 = D_124 = D_34 = 0 (s_12 + s_56 = m^2), no on-shell KLT kernel (S_3 != 0) works for 4D mYM (+ any 6-pt KK contacts), and no single-species 4D mYM EFT with YM cubic coupling and arbitrary local 4-, 5-, 6-pt KK contacts has local 6-pt BCJ numerators or a local m_6^{-1} double copy, even on pure 6-graviton states.

Which open part does this address?: The 4D uniform-mass, adjoint, KK-satisfying massive spin-1 sector of PC-11993: exact 5-point locality/factorization (standard BCJ/KLT, generalized on-shell KLT kernels, higher-derivative EFT deformations, and a numerator-level Lambda_3 5-point amplitude) and 6-point obstructions to both generalized on-shell KLT kernels and all-order (n >= 4) EFT completions under standard BCJ/KLT.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: public repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- L. A. Johnson, C. R. T. Jones, S. Paranjape, "Constraints on a Massive Double-Copy and Applications to Massive Gravity", JHEP 02 (2021) 148, DOI 10.1007/JHEP02(2021)148, https://arxiv.org/abs/2004.12948 (arXiv:2004.12948v2 TeX inspected)
- A. Momeni, J. Rumbutis, A. J. Tolley, "Massive Gravity from Double Copy", JHEP 12 (2020) 030, DOI 10.1007/JHEP12(2020)030, https://arxiv.org/abs/2004.07853 (arXiv:2004.07853v3 TeX inspected)
- A. Momeni, J. Rumbutis, A. J. Tolley, "Kaluza-Klein from Colour-Kinematics Duality for Massive Fields", JHEP 08 (2021) 081, DOI 10.1007/JHEP08(2021)081, https://arxiv.org/abs/2012.09711 (arXiv:2012.09711v2 TeX inspected)
- M. Carrillo González, A. Momeni, J. Rumbutis, "Massive Double Copy in Three Spacetime Dimensions", JHEP 08 (2021) 116, DOI 10.1007/JHEP08(2021)116, https://arxiv.org/abs/2107.00611 (arXiv:2107.00611v2 TeX inspected)
- H.-H. Chi, H. Elvang, A. Herderschee, C. R. T. Jones, S. Paranjape, "Generalizations of the Double-Copy: the KLT Bootstrap", JHEP 03 (2022) 077, DOI 10.1007/JHEP03(2022)077, https://arxiv.org/abs/2106.12600 (arXiv:2106.12600v1 TeX inspected)
- T. Adamo et al., "Snowmass White Paper: the Double Copy and its Applications" (2022, unrefereed white paper; cited only for problem context), https://arxiv.org/abs/2204.06547 (arXiv:2204.06547v1 TeX inspected)
- L. Engelbrecht, C. R. T. Jones, S. Paranjape, "Supersymmetric Massive Gravity", JHEP 10 (2022) 130, DOI 10.1007/JHEP10(2022)130, https://arxiv.org/abs/2205.12982 (arXiv:2205.12982v2 TeX inspected)

Tools used: <PLACEHOLDER: AI agent/model and software used; exact verification script uses Python 3.13.18 and python-flint 0.9.0; exploratory checks also used SymPy 1.14.0 and mpmath 1.3.0 (not imported by verify.py)>

AI trajectory: <PLACEHOLDER: link to redacted session trajectory, or "not applicable" if manual>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>

Notes: Claim is strictly "partial result". Open cases outside our theorems: higher-derivative cubic deformations (F^3, F^2 F_tilde) in Theorem 6; combining arbitrary 4-/5-pt EFT deformations with a non-standard 6-pt kernel S_6 != m_6^{-1}; non-KK (n-1)! or multi-trace color structures; extended or non-uniform mass spectra (extra exchanged states, Higgsed/bimetric/deconstructed theories); decoupling the massive dilaton (the symmetric mYM double copy exchanges h + phi, as in 2004.07853 and 2004.12948); matching M_5^{local} to full finite-m 5-pt dRGT + dilaton away from its 10 physical poles; and extending non-KLT numerator-level pairings such as M_5^{local} to n >= 6. For all seven cited sources, arXiv TeX sources (not publisher PDFs) were inspected, and Crossref update queries on all six journal DOIs returned 0 errata/updates. Note that the standalone verifier verify.py uses only exact integer, rational, modular, and multivariate-polynomial arithmetic (no floating-point arithmetic, no randomness, no assert statements; 71,598 exact checks passed: 3,152 algebraic/structural and 68,446 modular-inversion nonzero guards, byte-identical across four clean-directory replay modes); its output in check_output.txt is not an official Physics Commons checker verdict.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
