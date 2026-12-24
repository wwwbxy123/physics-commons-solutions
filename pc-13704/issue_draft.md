Title: [PC-13704] Solution: AdS continuation of black-hole contributions to the no-boundary state across reduced sectors and KSW allowability

Problem: PC-13704 AdS continuation of black-hole contributions to the no-boundary state (https://openrsi.foundation/openrsi-physics/#commons/p/PC-13704)
Result: In the 4D asymptotic SO(3) x U(1) horizon-radius reduction (Model A) under Lambda(alpha) = -(3/ell^2) exp(i s alpha) (alpha: 0 -> pi, s = -1), continuing [0, infinity) at fixed aspect ratio L = R_1/R_2 > L_c = 2*pi/sqrt(3) (Prescription I) crosses one Stokes wall at alpha_St = arctan(2(y^2 - 1)^(3/2)/(3y^2 - 2)) (y = L/L_c) and lands on arg(rho_+) = pi/6 with (n_0, |n_-|, n_+) = (1, 1, 0), isolating the positive-mass Nariai saddle with tree-level ratio exp(-S_dS/3) and excluding the negative-mass saddle; fixed real beta (Prescription II) fails, and the finite-cavity York integral on [0, R] (Model B, R > ell) is swamped by the wall endpoint r_+ = R. Prescription I extends to d = q + 2 >= 4 (excluding the d = 6, 10 large black-hole runaways, n_large = 0) and to 4D Kerr-(A)dS at fixed twist, whereas in the Kantowski-Sachs lapse integral (Model C, omega = 1) an interval-certified Morse-Lefschetz and winding-number proof at (R_2, L, Lambda) = (10, 5, 3) establishes [Gamma^+] = -J_S1 + J_S2 + J_S4 and [Gamma^-] = J_S0 - J_S1 + J_S2, enforcing equal-weight negative-mass contamination |n(S_0)| + |n(S_4)| >= |n(S_1)|. We also prove the sharp 4D KSW threshold L > 2*sqrt(2)*pi/sqrt(3) (showing KSW is neither necessary nor sufficient for AdS-cycle contribution); full infinite-dimensional cycle selection and one-loop/observer pair-creation factors remain open.
Which open part does this address?: Exact Picard-Lefschetz continuation of the defining AdS integration cycle across the asymptotic horizon-radius (4D, general d, and 4D Kerr-(A)dS), finite-cavity York, and two-variable Kantowski-Sachs minisuperspace reductions, sharp 4D KSW allowability threshold, and tree-level pair-creation comparison (full infinite-dimensional gravitational path integral remains open)
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public GitHub repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, log.md, and issue_draft.md>
Sources used:
- J.-L. Lehners, Phys. Rev. D 104, 063527 (2021), https://doi.org/10.1103/PhysRevD.104.063527, https://arxiv.org/abs/2105.12075 (read from arXiv v2 PDF; published PRD PDF paywalled)
- A. Di Tucci, M. P. Heller, and J.-L. Lehners, Phys. Rev. D 102, 086011 (2020), https://doi.org/10.1103/PhysRevD.102.086011, https://arxiv.org/abs/2007.04872
- G. J. Turiaci and C.-H. Wu, JHEP 07 (2025) 158, https://doi.org/10.1007/JHEP07(2025)158, https://arxiv.org/abs/2503.14639
- X. Shi, G. J. Turiaci, and C.-H. Wu, JHEP 08 (2026) 191, https://doi.org/10.1007/JHEP08(2026)191, https://arxiv.org/abs/2605.03015
- R. Mahajan and K. Singhi, JHEP 11 (2025) 164, https://doi.org/10.1007/JHEP11(2025)164, https://arxiv.org/abs/2509.08883
- M. Kolanowski and D. Marolf, JHEP 12 (2026) 087, https://doi.org/10.1007/JHEP12(2026)087, https://arxiv.org/abs/2603.24681
- J. Maldacena, G. J. Turiaci, and Z. Yang, JHEP 01 (2021) 139, https://doi.org/10.1007/JHEP01(2021)139, https://arxiv.org/abs/1904.01911
- G. Conti and T. Hertog, JHEP 06 (2015) 101, https://doi.org/10.1007/JHEP06(2015)101, https://arxiv.org/abs/1412.3728
- D. Marolf, JHEP 07 (2022) 108, https://doi.org/10.1007/JHEP07(2022)108, https://arxiv.org/abs/2203.07421
- K. Singhi, JHEP 02 (2026) 138, https://doi.org/10.1007/JHEP02(2026)138, https://arxiv.org/abs/2510.01313
- C. Jonas, J.-L. Lehners, and J. Quintin, JHEP 08 (2022) 284, https://doi.org/10.1007/JHEP08(2022)284, https://arxiv.org/abs/2205.15332
- V. Ivo, Y.-Z. Li, and J. Maldacena, JHEP 02 (2025) 124, https://doi.org/10.1007/JHEP02(2025)124, https://arxiv.org/abs/2409.14218
- M. Kontsevich and G. Segal, Quart. J. Math. Oxford Ser. 72, 673 (2021), https://doi.org/10.1093/qmath/haab027, https://arxiv.org/abs/2105.10161
- J. B. Hartle and S. W. Hawking, Phys. Rev. D 28, 2960 (1983), https://doi.org/10.1103/PhysRevD.28.2960
- S. W. Hawking and D. N. Page, Commun. Math. Phys. 87, 577 (1983), https://doi.org/10.1007/BF01208266
- J. W. York Jr., Phys. Rev. D 33, 2092 (1986), https://doi.org/10.1103/PhysRevD.33.2092
- R. Bousso and S. W. Hawking, Phys. Rev. D 54, 6312 (1996), https://doi.org/10.1103/PhysRevD.54.6312
- E. Witten, https://arxiv.org/abs/2111.06514 (unrefereed preprint; background only)
- J. Cotler, P. Dhivakar, W. Harvey, V. Ivo, and K. Jensen, https://arxiv.org/abs/2610.23743 (unrefereed preprint; comparison only, not a premise)
Tools used: Python 3.13.18 (`sys`, `fractions`), `sympy` 1.14.0, and `python-flint` 0.9.0 (`arb`/`acb`) for standalone exact/interval verification (`verify.py`, 5,296 checks, 0 failures); exploratory discovery, ODE thimble tracing, and independent quadrature cross-checks (not used by `verify.py`) used Python 3.13.18 with `numpy` 2.5.5, `scipy` 1.18.1, `mpmath` 1.3.0, and Python standard library (`math`, `cmath`, `json`, `urllib`, `re`, `pathlib`, `time`, `datetime`, `ast`, `subprocess`, `tempfile`); document retrieval, LaTeX checks, replay testing, and read-only metadata audits used `curl` 8.23.0, `pdftotext` 26.07.0, `pdflatex` (pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026), `gh` 2.46.0, and standard shell utilities (`bash`, `env`, `nice`, `ulimit`, `time`, `sha256sum`, `cmp`, `diff`, `wc`, `awk`, `head`, `tail`, `cp`, `mkdir`, `rm`, `ls`, `chmod`, `test`); <PLACEHOLDER: AI agent/model disclosure to be filled by submitter>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or 'not applicable'>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: All theorems are proved unconditionally in their stated symmetry-reduced gravitational sectors (asymptotic SO(3) x U(1) horizon-radius integral in d = 4 and d = q + 2, 4D Kerr-(A)dS at fixed twist, finite-cavity York integral, and Di Tucci-Heller-Lehners Kantowski-Sachs lapse integral) and certified offline by verify.py (6 clean-directory env -i replays byte-identical with 0 B stderr; 7/7 negative mutations rejected). No unrefereed preprint is used as an unconditional premise; Crossref filter=updates: and INSPIRE audits confirm 0 errata and 0 withdrawals across all 17 cited published journal DOIs. Full infinite-dimensional gravitational path-integral cycle selection and one-loop/observer pair-creation factors remain open.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
