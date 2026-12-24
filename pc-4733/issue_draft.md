Title: [PC-4733] Solution: Obstruction to pure local dlog representations for all L >= 2, n >= 8

Problem: PC-4733 Range of the pure local dlog representation for full-color N = 4 super-Yang–Mills MHV amplitudes (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4733)
Result: We prove (Theorem 1) that for every loop order L >= 2 and multiplicity n >= 8, four-dimensional full-color N = 4 SYM MHV amplitudes admit no local Feynman-propagator integrand representation (up to 3L - 3 + n propagators, including contact diagrams) whose loop factors are pure dlog 4L-forms with algebraic arguments and no termwise poles at infinite loop momentum, at any very general kinematic point (including full-measure real (1,3) Lorentzian kinematics). The obstruction holds even for arbitrary Q-dlog forms and arbitrary complex color-and-Grassmann coefficients, in the formal f^{abc} formulation, for SU(N_c) with all N_c >= n at L = 2 and all N_c >= n except at most floor((L - 1)/2) values at L >= 3, and for SU(2) at (2, 8), by combining an eight-term residue identity on the K3 tardigrade cut (proved via Picard-group localization, soft limits, and an I_2 degeneration) with collinear reduction and L - 2 BCFW-bridge rungs. Two sharpness propositions show that the single-diagram 8-point hexabox-B cut admits an infinity-free dlog 2-form on the K3 surface, that allowing poles on L_+- breaks the identity, and that the 7-point hexabox-B cut admits a 9-propagator local Q-dlog 8-form vanishing on the elliptic collinear 7-cut.
Which open part does this address?: The open quadrant L >= 3, n >= 8 (resolved in the negative), together with a rigorous proof for L = 2, n >= 8 across the unrestricted local-diagram ansatz (up to 3L - 3 + n propagators, beyond the 8-propagator heuristic expectation in arXiv:1909.09131 Sec. 2.2). The cases (2, 6), (2, 7), and L >= 3 with 4 <= n <= 7 (except (3, 4)) remain open; (1, n) is not treated.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist>
Sources used:
  - Bern, Herrmann, Litsey, Stankowicz, Trnka, JHEP 06 (2016) 098 — https://doi.org/10.1007/JHEP06(2016)098 — https://arxiv.org/abs/1512.08591
  - Bourjaily, Herrmann, Langer, McLeod, Trnka, JHEP 12 (2019) 073 — https://doi.org/10.1007/JHEP12(2019)073 — https://arxiv.org/abs/1909.09131
  - Bourjaily, Herrmann, Langer, McLeod, Trnka, Phys. Rev. Lett. 124, 111603 (2020) — https://doi.org/10.1103/PhysRevLett.124.111603 — https://arxiv.org/abs/1911.09106
  - Bern, Herrmann, Litsey, Stankowicz, Trnka, JHEP 06 (2015) 202 — https://doi.org/10.1007/JHEP06(2015)202 — https://arxiv.org/abs/1412.8584
  - Bourjaily, McLeod, von Hippel, Wilhelm, Phys. Rev. Lett. 122, 031601 (2019) — https://doi.org/10.1103/PhysRevLett.122.031601 — https://arxiv.org/abs/1810.07689
  - Del Duca, Dixon, Maltoni, Nucl. Phys. B 571 (2000) 51–70 — https://doi.org/10.1016/S0550-3213(99)00809-3 — https://arxiv.org/abs/hep-ph/9910563
  - Cao, Yang, Zhang, unrefereed preprint (2026) — https://arxiv.org/abs/2612.28027
Tools used: <PLACEHOLDER: AI agents and models used>; software: Python 3.13.18 and python-flint 0.9.0 (final verifier); exploratory mpmath 1.3.0, numpy 2.5.5, and sympy 1.14.0; pdftotext, pdflatex, curl, gh
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: This problem has no official checking program; check_output.txt records the output of our own standalone offline exact-rational script verify.py (Python 3.13.18, python-flint 0.9.0; all 9 checks pass, byte-identical across 4 clean-directory replays). Scope assumptions: strictly 4D loop momenta (no mu-terms), algebraic dlog arguments, and no pole at infinite loop momentum at any step in the cut structure (following arXiv:1412.8584 Sec. 2.3). Representations allowing termwise poles at infinity, as well as SU(N_c) for 2 <= N_c < n (other than (2, 8, 2)) and at most floor((L - 1)/2) values N_c >= n for L >= 3, are left open. Proposition 3 does not prove absence of simultaneous-infinity poles for the 7-point 9-propagator form or construct the full (2, 7) amplitude. Publisher SCOAP3 PDFs were inspected for arXiv:1512.08591, arXiv:1909.09131, and arXiv:1911.09106; only arXiv PDFs were inspected for the other four sources. Two minor catalog citation discrepancies are noted in proof.md: arXiv:1909.09131 is JHEP 12 (2019) 073 (not JHEP 01 (2020) 157, an unrelated paper), and the conjectured representation in arXiv:1512.08591 Sec. 3.1 is Eq. (3.6) on p. 15 (not Eq. (25)).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
