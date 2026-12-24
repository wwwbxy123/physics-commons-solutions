Title: [PC-1967] Solution: Dispersive bounds, quartic realizability, and d=3 luminal rigidity for cubic and quartic superfluid EFT couplings (partial result)

Problem: PC-1967 Ultraviolet consistency bounds on effective field theories with spontaneously broken Lorentz invariance - https://openrsi.foundation/openrsi-physics/#commons/p/PC-1967

Result: For isotropic T = 0 relativistic U(1) superfluids in d >= 3, we prove a subtracted Leontovich-Stieltjes representation using UV growth only along a single imaginary ray, and derive necessary UV consistency bounds on the field-redefinition-invariant cubic and quartic LO Wilson coefficients P_3 and P_4 without assuming S-matrix analyticity. First, a globally stable, strictly quartic three-scalar model (super-renormalizable in d = 3; renormalizable below a Landau pole in d = 4) realizes every c_s in (0, 1) and every dimensionless pair (lambda_3, lambda_4) in R^2 at tree level as g -> 0, giving an explicit violation (c_s^2 = 1/2, lambda_3 = 0, lambda_4 = -50, f_GM(1) = -387/64, c_4 = -25/16) of prior S-matrix bounds and ruling out pure-LO bounds in c_s alone. Second, retaining exact two-phonon cuts yields two-sided bounds on lambda_3 from G_R^{00} in all d >= 3 (tightening d = 3 conformal bounds to b + d - 4 c_3 >= (1 - eps) sqrt(2)/(128 pi) (omega_*/mu) and d >= (1 - eps) sqrt(2)/(1024 pi) (omega_*/mu), plus an h_4-dominated three-phonon bound on P_4), a contact-term-free pure-LO-LHS bound on lambda_3 and c_s^2 < 1 for single relevant CFT deformations with Delta in ((d-2)/2, d/2), Landau-Kolmogorov bounds on |P_3| from passive mu-shifts, and conditional d = 3 luminal (c_s = 1) rigidity P_3 = P_4 = P_5 = 0, P_6 >= 0 and g_{3,2} = g_{3,3} = 0.

Which open part does this address?: Necessary UV consistency inequalities (and a complementary realizability/no-go theorem) for genuinely independent LO Wilson coefficients first entering at cubic (P_3) and quartic (P_4) order in fluctuations, modulo field redefinitions, for isotropic T = 0 relativistic U(1) superfluids in d >= 3, including the near-luminal and d = 3 luminal (c_s = 1) limits.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- [1] P. Creminelli, O. Janssen, L. Senatore, JHEP 09 (2022) 201, arXiv:2207.14224 - https://doi.org/10.1007/JHEP09(2022)201
- [2] F. Serra, L. G. Trombetta, Phys. Rev. D 113, 065021 (2026), arXiv:2412.19745 - https://doi.org/10.1103/5gqj-g2kq
- [3] L. Hui, A. Nicolis, A. Podo, S. Zhou, JHEP 07 (2025) 188, arXiv:2502.04215 - https://doi.org/10.1007/JHEP07(2025)188
- [4] P. Creminelli, A. Longo, B. Salehian, A. Zahed, JHEP 06 (2026) 135, arXiv:2512.10843 - https://doi.org/10.1007/JHEP06(2026)135
- [5] A. Adams, N. Arkani-Hamed, S. Dubovsky, A. Nicolis, R. Rattazzi, JHEP 10 (2006) 014, arXiv:hep-th/0602178v2 - https://doi.org/10.1088/1126-6708/2006/10/014
- [6] P. Creminelli, M. Delladio, O. Janssen, A. Longo, L. Senatore, JHEP 06 (2024) 201, arXiv:2312.08441 - https://doi.org/10.1007/JHEP06(2024)201
- [7] L. Hui, I. Kourkoulou, A. Nicolis, A. Podo, S. Zhou, JHEP 04 (2024) 145, arXiv:2312.08440 - https://doi.org/10.1007/JHEP04(2024)145
- [8] D. Baumann, D. Green, H. Lee, R. A. Porto, Phys. Rev. D 93, 023523 (2016), arXiv:1502.07304v2 - https://doi.org/10.1103/PhysRevD.93.023523
- [9] T. Grall, S. Melville, Phys. Rev. D 105, L121301 (2022), arXiv:2102.05683 - https://doi.org/10.1103/PhysRevD.105.L121301
- [10] P. Creminelli, M. Mancini, W. P. McBlain (2026), unrefereed preprint arXiv:2611.17407v1 - https://arxiv.org/abs/2611.17407v1
- [11] K. Aoki, S. Mukohyama, R. Namba, JCAP 10 (2021) 079, arXiv:2107.01755v2 - https://doi.org/10.1088/1475-7516/2021/10/079

Tools used: <PLACEHOLDER: AI agents, models, and other software used; standalone verification uses Python 3.13.18, SymPy 1.14.0, and python-flint 0.9.0; exploratory/auxiliary tools used in the session: numpy 2.5.5, scipy 1.18.1, mpmath 1.3.0, pdftotext 26.07.0, and pdflatex (TeX Live 2026)>

AI trajectory: <PLACEHOLDER: link to redacted session trajectory or path in the materials>

Contributors: <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>

Notes: Claimed as a partial result. The bounds apply to isotropic T = 0 relativistic U(1) superfluids (not arbitrary boost-breaking states such as thermal fluids, solids, or inflation), assume explicit single-ray UV growth (satisfied by UV CFTs) and explicit IR EFT spectral/asymptotic matching hypotheses with scale omega_* and remainder tolerance eps (not constructively proved EFT error bounds). Theorem 1 is exact at tree level with O(g^2) perturbative loop corrections (in d = 4, quartic scalars carry a UV Landau pole at mu exp(c/g^2)). Theorem 3(2) requires a single relevant deformation with Delta in ((d-2)/2, d/2) in the CFT-zeroed scheme P(0, 0) = 0; a d = 3 free massive Dirac fermion (Delta = 2) verifies necessity of Delta < d/2. Theorem 4(3) assumes parity invariance and an explicit collinear-IR EFT matching hypothesis (A5c), noting the attractive h_4 > 0 sub-collinear two-body bound-state pole at s_12 = -m_*^2 and leaving d >= 4 and P^{(n)} (n >= 6) open. For [1, 2, 3, 4, 6, 7, 9] the published SCOAP3 PDFs were inspected; for [5, 8, 10, 11] the arXiv PDFs were inspected (and [10] is unrefereed and not relied upon as a black box). All 10 published DOIs had 0 Crossref updates/errata as of 2026-12-24. All calculations are checked offline by verify.py; check_output.txt records that standalone-verifier output and is not an official checker verdict.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
