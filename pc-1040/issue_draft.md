[PC-1040] Solution: Exact O(GM^2) soft-graviton obstructions, Weber regulator removal, and certified NLL positivity bounds for c_2 and c_3

Problem: PC-1040 Four-dimensional gravitational positivity beyond leading soft logarithms (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1040)

Result: For identical massless shift-symmetric scalars coupled to 4D Einstein gravity at threshold M, resolution eps, g = G M^2, and fixed lambda = g log(M/eps) in [0, lambda_0) (lambda_0 in (0.9632, 0.9633)), we prove four unconditional theorems (Theorems 1-4) and conditional all-lambda NLL bounds on c_2 and c_3 at order O(g) under explicit hypotheses H1-H5 (Theorem 5). First, the regulator-independent soft mismatch Delta K = (Gs/pi)[F(y) + (2 log kappa) H_1(y)] - 2i Gs log kappa forces unique matching kappa = 1, breaks partial-wave positivity of Im M_eps at O(g) (f_4 = -0.0043354 < 0, f_6 = -0.0018020 < 0), destabilizes generic c_3 M^2 <= 3 c_2 functionals (witness F2_bad, gamma_F(1) = -0.514146 < -1/2), and fails above S_* = M^2 exp(eta/sqrt(g)) (P_0_tilde < -47); second, exact partial fractions prove the uniform-q 1/(4 pi^2) coefficient (-16 C_psi lambda^2) and resolve three discrepancies in JHEP 07 (2026) 235, while Weber's eikonal integral removes the IR regulator at q_* = eps g^(-4) with zero O(g) shift. Finally, three exact-rational Bernstein functionals are certified for all even spins ell >= 0 on x in [exp(-eta/sqrt(g)), 1], giving RG-invariant conditional NLL bounds on c_2 (C_psi = 84, O(g) shift -4797.153 g), c_3 M^2 <= 3 c_2 (C_psi = 627, min gamma_F > 1/3), and c_3 M^2 >= -(120/11) c_2 (C_psi = 424.2).

Which open part does this address?: Extends finite-resolution 4D gravitational dispersion relations for c_2 and c_3 to first subleading order O(G M^2) at fixed G M^2 log(M/eps) by characterizing all four O(G M^2) obstructions (Theorem 1), proving the uniform-q 1/(4 pi^2) coefficient and all-lambda resummation (Theorem 2), proving finite IR-regulator removal with zero O(g) constant shift via Weber's eikonal integral without a UV Regge model (Theorem 3), certifying all-spin F-perturbed positivity for three exact-rational functionals on [exp(-eta/sqrt(g)), 1] (Theorem 4), and deriving conditional NLL bounds on c_2 and c_3 under explicit hypotheses H1-H5 (Theorem 5). Nonperturbative proofs of fixed-q^2 analyticity/Regge boundedness (H1-H2) and trans-Planckian soft/tail control (H3-H4) remain open.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public GitHub repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- A. Adams, N. Arkani-Hamed, S. Dubovsky, A. Nicolis, and R. Rattazzi, JHEP 10 (2006) 014, https://doi.org/10.1088/1126-6708/2006/10/014
- J. Tokuda, K. Aoki, and S. Hirano, JHEP 11 (2020) 054, https://doi.org/10.1007/JHEP11(2020)054
- S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, JHEP 07 (2021) 110, https://doi.org/10.1007/JHEP07(2021)110
- T. Noumi and J. Tokuda, JHEP 06 (2023) 032, https://doi.org/10.1007/JHEP06(2023)032
- C.-H. Chang and J. Parra-Martinez, JHEP 08 (2025) 175, https://doi.org/10.1007/JHEP08(2025)175
- C. Beadle, G. Isabella, D. Perrone, S. Ricossa, F. Riva, and F. Serra, JHEP 06 (2025) 209, https://doi.org/10.1007/JHEP06(2025)209
- L. Lippstreu, JHEP 12 (2026) 072, https://doi.org/10.1007/JHEP12(2026)072
- B. Bellazzini, J. Berman, G. Isabella, F. Riva, M. Romano, and F. Sciotti, JHEP 07 (2026) 235, https://doi.org/10.1007/JHEP07(2026)235 and arXiv:2512.13780v3, https://arxiv.org/abs/2512.13780
- J. Fernandez, M. Ruhdorfer, and J. Serra, JHEP 06 (2026) 259, https://doi.org/10.1007/JHEP06(2026)259
- Z. Dong, arXiv:2610.19149v2 (unrefereed preprint), https://arxiv.org/abs/2610.19149
- Z. Dong, arXiv:2611.14721v1 (unrefereed preprint), https://arxiv.org/abs/2611.14721
- Whetstone Math, hexagon:2612.04879v1 (unrefereed preprint), https://hexagonmath.org/abs/2612.04879v1

Tools used: <PLACEHOLDER: AI agent/model disclosure>; software and CLI tools used: Python 3, SymPy, python-flint (arb/acb), mpmath, NumPy, SciPy (HiGHS linprog), pdftotext, pdfinfo, pdflatex, curl, and gh (read-only).

AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>

Contributors:
<PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>

Notes: Although PC-1040 has no official checking program, all unconditional theorems (Theorems 1-4), one-loop CDR amplitudes, 4D CoM two-body unitarity cuts, uniform-q partial-fraction identities, Weber eikonal identities, three-region plus F-perturbation all-spin kernel certificates, obstruction witnesses, and NLL constants are reproduced offline by standalone verify.py using fractions.Fraction, SymPy (for exact polynomial/series algebra; note SymPy internals may call floating-point helpers outside certified gates), and certified python-flint arb/acb ball arithmetic with explicit analytic branch-cut checks. Theorem 5 and Corollaries 5.1-5.3 are conditional on explicitly stated S-matrix hypotheses H1-H5. Unrefereed preprints (arXiv:2610.19149v2, arXiv:2611.14721v1, hexagon:2612.04879v1) were opened for context and scope comparison only and are never used as premises. Normalization conventions follow the problem statement (c_2 multiplying s^2+t^2+u^2, c_3 multiplying stu; c_2 = g_2 = c_hat_{2,0}/2, c_3 = g_3 = c_hat_{3,1}).

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
