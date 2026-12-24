# [PC-2759] Solution: Perturbative scaling, geometric conditions, and smooth-orientifold realizations of the Berg–Haack–Pajer conjecture

Problem: PC-2759 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2759)

Result: We derive perturbative scaling laws, chiral-coordinate integrability equations, extended no-scale identities, and explicit smooth-orientifold realizations for the Berg-Haack-Pajer (BHP) conjecture in four-dimensional N=1 type IIB compactifications. For an arbitrary smooth Calabi-Yau intersection ring, we prove the one-loop Lie-derivative decomposition separating genuine Kahler corrections from pure coordinate redefinitions, show via adjunction and holomorphic involution linearization that localized one-loop R_8^2 couplings are strictly linear in two-cycle volumes while distinct smooth O7-planes never intersect (creating a dichotomy between local SO(8) tadpole cancellation and smooth genus >= 1 BHP winding curves accompanied by dominant codimension-two logarithms), and establish an exact logarithmic extended no-scale operator, a multi-modulus translation identity restoring off-diagonal cross-terms and two-loop sensitivity in delta V_2, and exact (S, U) Schur-complement decoupling at degree -1. Complete convention-pinned realizations are worked out on resolved T^6/Z_3 / I_6 and the smooth K3-fibred orientifold P^4_{[1,1,2,2,6]}[12] / (z_5 -> -z_5) with toroidal orbifold matching and offline symbolic/interval verification, while direct non-toroidal worldsheet CFT evaluation of the complex-structure Wilson coefficients remains open.

Which open part does this address?: All structural and smooth-orientifold parts of PC-2759 (geometric and brane conditions for the BHP KK and winding scalings, same-order additional terms, chiral-coordinate and Kahler-metric conventions, and explicit smooth orientifold realizations); direct worldsheet CFT computation of complex-structure-dependent Wilson coefficients on generic smooth non-toroidal Calabi-Yau orientifolds remains open.

Earlier submissions this builds on: None.

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to uploaded submission archive containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- https://arxiv.org/abs/hep-th/0105097 (https://doi.org/10.1103/PhysRevD.66.106006)
- https://arxiv.org/abs/hep-th/0204254 (https://doi.org/10.1088/1126-6708/2002/06/060)
- https://arxiv.org/abs/hep-th/0502058 (https://doi.org/10.1088/1126-6708/2005/03/007)
- https://arxiv.org/abs/hep-th/0507131 (https://doi.org/10.1016/j.physletb.2005.08.024)
- https://arxiv.org/abs/hep-th/0508043 (https://doi.org/10.1088/1126-6708/2005/11/030)
- https://arxiv.org/abs/hep-th/0609014 (https://doi.org/10.4310/ATMP.2008.v12.n1.a2)
- https://arxiv.org/abs/0704.0737 (https://doi.org/10.1088/1126-6708/2007/09/031)
- https://arxiv.org/abs/0708.1873 (https://doi.org/10.1088/1126-6708/2008/01/052)
- https://arxiv.org/abs/1312.1376 (https://doi.org/10.1016/j.nuclphysb.2015.12.011)
- https://arxiv.org/abs/1407.0027 (https://doi.org/10.1007/JHEP12(2014)077)
- https://arxiv.org/abs/1506.06756 (https://doi.org/10.1007/JHEP10(2015)050)
- https://arxiv.org/abs/1511.03957 (https://doi.org/10.1007/JHEP02(2016)160)
- https://arxiv.org/abs/1805.00817 (https://doi.org/10.1007/JHEP08(2018)019)
- https://arxiv.org/abs/1909.10525 (https://doi.org/10.1007/JHEP01(2020)149)
- https://arxiv.org/abs/2204.06009 (https://doi.org/10.1007/JHEP09(2022)091)
- https://arxiv.org/abs/2403.04831 (https://doi.org/10.1007/JHEP07(2024)289)
- https://arxiv.org/abs/2406.13751 (https://doi.org/10.1103/PhysRevD.111.086015)
- https://arxiv.org/abs/2603.13470 (https://doi.org/10.1103/ypyx-mg6r)
- https://arxiv.org/abs/2604.16281 (https://doi.org/10.1007/s10714-026-03538-x)
- https://arxiv.org/abs/2608.00376 (https://doi.org/10.1007/JHEP11(2026)151)

Tools used:
- Verification (`verify.py`): Python 3.13.18 (stdlib `fractions.Fraction`), SymPy 1.14.0, python-flint 0.9.0 (`arb` 50-digit certified ball arithmetic).
- Exploratory symbolic checks, literature retrieval, and document validation (not imported by `verify.py`): exploratory Python 3.13.18 scripts using SymPy 1.14.0, python-flint 0.9.0, and Python stdlib modules (`collections`, `datetime`, `json`, `pathlib`, `re`, `subprocess`, `sys`, `time`, `urllib.parse`, `urllib.request`), GitHub CLI `gh` (read-only issue search), Poppler `pdftotext` 26.07.0 (primary-source literature extraction), and `pdfTeX` 3.141592653-2.6-1.40.29 (`pdflatex`, LaTeX math compilation verification).
- <PLACEHOLDER: AI assistant / model details and human review notes>

AI trajectory: <PLACEHOLDER: link to or summary of AI-assisted work log>

Contributors: <PLACEHOLDER: contributor names and affiliations>

Notes: All 20 cited references are peer-reviewed journal publications verified against INSPIRE-HEP and Crossref (`filter=updates:`, 0 errata/retractions). Every algebraic, topological, curvature, and transcendental-constant check in `proof.md` is reproduced deterministically offline by `verify.py`.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
