[PC-3465] Solution: Unconditional removal of horizon analyticity, global linearized Gutowski-Reall rigidity, and non-separable toric uniqueness theorems in 5D minimal gauged supergravity

Problem: PC-3465 Uniqueness of toric supersymmetric black holes in five-dimensional minimal gauged supergravity (https://openrsi.foundation/openrsi-physics/#commons/p/PC-3465)

Result: Using an exact cubic symplectic formulation of the eighth-order Gutowski-Reall Kahler-base PDE in 5D minimal gauged supergravity, we prove five unconditional partial uniqueness and rigidity theorems extending past horizon analyticity and separable/CKY classes. First, an autonomous logarithmic-coordinate ODE and exponential-weight energy proof removes horizon analyticity from SU(2)-symmetric and A^2 = B^2 toric uniqueness (sharp threshold alpha_+ = sqrt((4 + 8 A^2)/3) in (2/sqrt(3), 2)). Second, without separability or CKY forms, we prove all-orders and real-analytic CCLP uniqueness for every A^2 != B^2 with Abreu-smooth horizon remainder (Class I), derive the exact A^2 = B^2 Class II spectrum P(alpha, L; A^2) (generic rigidity outside a measure-zero set, sharp k = 2 ceiling (16 + sqrt(106))/75, and an unobstructed formal Class II non-GR series at A^2 = 1/6 whose k = 3 mode breaks Class I smoothness), prove zero-resonance-exclusion local uniqueness for GNC-analytic bases with single-affine-coordinate scalar curvature R = R(c_1 x_1 + c_2 x_2) alongside cscK/extremal impossibility, and establish global linearized non-separable rigidity of full Gutowski-Reall for all A^2 in (0, 1) and all l >= 0 via a Bernstein-certified 7-square coercive factorization with lower bound (71/4320)(1 - A^2) int |psi_l|^2 d rho.

Which open part does this address?: Unconditional removal of the horizon-analyticity assumption in SU(2) and enhanced-symmetry (A^2 = B^2) toric uniqueness; non-separable, non-CKY uniqueness for Class I A^2 != B^2 horizons, generic Class II GNC-analytic A^2 = B^2 horizons, and single-affine-coordinate scalar curvature; and global linearized non-separable rigidity of the full Gutowski-Reall black hole for all A^2 in (0, 1) and all multipoles l >= 0. Full unrestricted nonlinear global uniqueness for non-separable, non-CKY Class II GNC-smooth exteriors and large-amplitude multi-black-hole or black-lens exteriors remains open.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: public repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, log.md>

Sources used:
- H. K. Kunduri and J. Lucietti, Classification of near-horizon geometries of extremal black holes, Living Rev. Rel. 16 (2013) 8 (published PDF inspected): https://arxiv.org/abs/1306.2517
- J. Lucietti and S. G. Ovchinnikov, Uniqueness of supersymmetric AdS5 black holes with SU(2) symmetry, Class. Quant. Grav. 38 (2021) 195019 (published v2 PDF inspected): https://arxiv.org/abs/2105.08542
- J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, On the uniqueness of supersymmetric AdS5 black holes with toric symmetry, Class. Quant. Grav. 39 (2022) 245006 (published v2 PDF inspected): https://arxiv.org/abs/2208.00896
- J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, All separable supersymmetric AdS5 black holes, JHEP 05 (2024) 062 (published v2 PDF inspected): https://arxiv.org/abs/2311.06124
- S. G. Ovchinnikov, All toric Kähler surfaces with twistor 2-forms, Commun. Math. Phys. 406 (2025) 291 (published v2 PDF inspected): https://arxiv.org/abs/2412.21114
- S. G. Ovchinnikov, Uniqueness of toric supersymmetric AdS5 black holes with hidden symmetry (unrefereed preprint, 13 Dec 2026; inspected for prior-art positioning only and not used as an unconditional premise): https://arxiv.org/abs/2612.21238
- Y. Zhou, Finite Determination of Einstein Metrics near Degenerate Killing Horizons (unrefereed preprint, 13 Dec 2026; inspected for prior-art positioning only; strictly Lambda > 0 vacuum cosmological horizons): https://arxiv.org/abs/2611.11495
- Foundational papers cited via the bibliographies of the inspected published PDFs: Gauntlett and Gutowski (Phys. Rev. D 68 (2003) 105009; Erratum Phys. Rev. D 70 (2004) 089901, https://arxiv.org/abs/hep-th/0304064), Gutowski and Reall (JHEP 02 (2004) 006, https://arxiv.org/abs/hep-th/0401042), Chong, Cvetic, Lu, and Pope (Phys. Rev. Lett. 95 (2005) 161301, https://arxiv.org/abs/hep-th/0506029), Kunduri, Lucietti, and Reall (JHEP 02 (2007) 026, https://arxiv.org/abs/hep-th/0611351), Cassani, Lorenzen, and Martelli (Class. Quant. Grav. 33 (2016) 115013, https://arxiv.org/abs/1510.01380), and Abreu (https://arxiv.org/abs/math/0004122).

Tools used: Exact verification script verify.py uses Python 3.13.18, SymPy 1.14.0, and the Python standard library fractions module (offline exact rational/symbolic arithmetic only, zero uncertified floats). Exploratory calculations (not imported by verify.py) additionally used NumPy 2.5.5 and SciPy 1.18.1 for periodic-grid non-variationality tests, Rayleigh-Ritz eigenvalue checks, and rational parameter search; curl, Python urllib, pdftotext, pdflatex, gh, and standard POSIX shell utilities were used for PDF retrieval/inspection, LaTeX validation, read-only issue/catalog checks, and deterministic replay packaging. <PLACEHOLDER: AI agent/model and human contribution disclosure>

AI trajectory: <PLACEHOLDER: link or path to redacted AI trajectory, or 'not applicable' for manual work>

Contributors:
<PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>

Notes: This is an honest partial result: full unrestricted nonlinear global uniqueness for non-separable, non-CKY Class II GNC-smooth toric exteriors and large-amplitude non-perturbative multi-black-hole or black-lens exteriors remains open. Two post-catalog unrefereed preprints (arXiv:2612.21238v1 and arXiv:2611.11495v2, dated 13 Dec 2026) were inspected for prior-art positioning and explicitly disclosed as unrefereed; none of Theorems 1-5 rely on any unrefereed preprint as an unconditional premise. Crossref API returned HTTP 429 on 2026-12-24, so journal bibliographic details were verified directly against the fetched published PDFs. All algebraic, differential-operator, resultant, Lagrange-concomitant, and Bernstein-positivity identities are verified offline by verify.py with byte-identical deterministic output across four clean-environment replays.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
