Title: [PC-5378] Solution: Smoothness, resonance, and separable-base no-go theorems for STU AdS5 supersymmetric black rings

Problem: PC-5378 Existence of globally asymptotically AdS5 supersymmetric black rings in STU gauged supergravity (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5378)
Result: In 5D $U(1)^3$ gauged STU supergravity ($X^1 X^2 X^3 = 1$, $X^I > 0$), we prove four obstructions to smooth supersymmetric black rings with compact $S^1 \times S^2$ horizon cross-section and supersymmetric Killing field $V$ ($V^2 = -f^2$) timelike on a dense open set of the exterior, without assuming analyticity or (in the first three) rotational symmetry. First, via the 5D bilinear $K(i\epsilon_1,\epsilon_2)$ and global first integrals (closing the $\alpha \equiv 0$ branch), the near-horizon geometry is uniquely the constant-scalar locally $\mathrm{AdS}_3 \times S^2$ solution with $\lambda > 0$ (up to an $SO(3)$ twist); second, a helicity-Gronwall estimate excludes constant-sign $f$ (in particular strictly timelike $V$) on any exterior collar of the horizon (and likewise for $T^3$). Third, a Carleman estimate and the leading $r^k$ equation force $\lambda/X^2 = k(k+1)/(\ell(\ell+1))$ for integers $1 \le k < \ell$ ($\ell \ge 2$), excluding all moduli outside a countable, measure-zero union of smooth curves (and integer dipoles such as $(-2,-5,9)$ and $(-4,-4,10)$); fourth, all separable toric Kahler bases (PT, CT, OT) are excluded near the horizon even for sign-changing $f$ on resonant moduli, while an explicit smooth circular linearized mode exists at every resonance.
Which open part does this address?: Partial exclusion of smooth supersymmetric $S^1 \times S^2$ horizons in 5D STU gauged supergravity: closes the $\alpha \equiv 0$ varying-moduli near-horizon branch without assumed rotational symmetry, rules out all solutions with constant-sign $f$ near the horizon (including $T^3$), restricts sign-changing $f$ solutions to the resonant locus $\lambda/X^2 = k(k+1)/(\ell(\ell+1))$ ($1 \le k < \ell$, a countable, dense, measure-zero union of smooth curves), and excludes separable toric Kahler bases (PT, CT, OT) near the horizon.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing proof.md, verify.py, check_output.txt, README.md, and log.md>
Sources used:
- J. B. Gutowski and H. S. Reall, JHEP 04 (2004) 048, DOI 10.1088/1126-6708/2004/04/048, https://arxiv.org/abs/hep-th/0401129
- H. K. Kunduri and J. Lucietti, JHEP 12 (2007) 015, DOI 10.1088/1126-6708/2007/12/015, https://arxiv.org/abs/0708.3695
- J. Grover, J. Gutowski, and W. A. Sabra, JHEP 11 (2014) 027, DOI 10.1007/JHEP11(2014)027, https://arxiv.org/abs/1306.0017
- U. Kayani, Class. Quantum Grav. 35 (2018) 125013, DOI 10.1088/1361-6382/aac30c, https://arxiv.org/abs/1801.08833
- T. Durgut and H. K. Kunduri, Phys. Rev. D 105 (2022) 064068, DOI 10.1103/PhysRevD.105.064068, https://arxiv.org/abs/2111.06831
- J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, JHEP 05 (2024) 062, DOI 10.1007/JHEP05(2024)062, https://arxiv.org/abs/2311.06124
- D. Cassani and E. Turetta, arXiv:2606.16986v2 (2026, unrefereed, context only), https://arxiv.org/abs/2606.16986
- U. Kayani, arXiv:2608.22509v2 (2026, unrefereed, context/comparison only), https://arxiv.org/abs/2608.22509
Tools used: <PLACEHOLDER: AI agents and models used; software: Python 3.13.18, SymPy 1.14.0, NumPy 2.5.5 (exploratory only), mpmath 1.3.0 (imported, exploratory), pdflatex, pdftotext>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: The problem has no official checking program; our own standalone offline SymPy script verify.py (output in check_output.txt) checks the algebraic, spinorial, differential-form, Carleman, polynomial, and linearized 5D supergravity identities used in proof.md. No proof relies on the unrefereed preprints arXiv:2606.16986v2 or arXiv:2608.22509v2; Theorem 1 relies on the refereed supersymmetry-enhancement result of Kayani (2018), arXiv:1801.08833v2 (noting a harmless factor 1/16 vs 1/8 in Eqs. (4.16) and (4.18)). For hep-th/0401129v3, 0708.3695v2, and 1801.08833v2, only the arXiv PDFs were opened (not publisher PDFs); for 1306.0017, 2111.06831, and 2311.06124, published SCOAP3 PDFs were opened. Remaining open: smooth globally asymptotically AdS5 black rings on the resonant locus $\lambda/X^2 = k(k+1)/(\ell(\ell+1))$ ($1 \le k < \ell$, a countable, dense, measure-zero union of smooth real-analytic curves) with sign-changing $f$ (evanescent ergosurface meeting the horizon) and, if toric, a non-separable Kahler base near the horizon, as well as non-smooth horizons with fractional leading exponents.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
