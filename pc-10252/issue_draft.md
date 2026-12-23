Title: [PC-10252] Solution: Superhyperbolic orbits are nowhere dense (hence meagre) for spatial N = 4

Problem: PC-10252 Measure and Baire category of superhyperbolic Newtonian orbits (https://openrsi.foundation/openrsi-physics/#commons/p/PC-10252)
Result: For the spatial Newtonian four-body problem (N = 4 in R^3), every choice of positive masses m_1, m_2, m_3, m_4 > 0, and every G > 0, we prove that the set S of initial conditions generating forward superhyperbolic orbits is nowhere dense, and therefore meagre, in the full phase space P = ((R^3)^4 \ Delta) x (R^3)^4, as well as in (R^3)^4 x (R^3)^4, the center-of-mass phase space, and the globally forward-existing set Omega_+ (and for all N >= 2, the lim and limsup definitions of S coincide and S is G_delta). Moreover, for N = 4, U = {limsup D(t)/t = infinity} = NAV = S union NC is nowhere dense in P (so NC is also nowhere dense), and NAV union Sing (hence S union Sing) is meagre and of Lebesgue measure zero in P. The proof combines the published N = 4 measure-zero theorems of Knauf (2018) and Fleischer-Knauf (2019) with a self-contained Graf-convexity lemma, a helicity obstruction (L . u_hat != 0) giving openness around fast 3+1 orbits, and an O(T^{-1/3} (ln T)^3) sheared-Jacobi volume bound showing zero-helicity fast 3+1 orbits are null; both measure zero and meagreness remain open for N >= 5.
Which open part does this address?: The Baire-category (meagreness) question for spatial N = 4 and all positive masses (completing spatial N = 4 together with Knauf 2018); both the Lebesgue-measure-zero and meagreness questions remain open for N >= 5.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL>
Sources used:
  - A. Knauf (2018), Asymptotic velocity for four celestial bodies, Phil. Trans. R. Soc. A 376(2131), 20170426 (opened arXiv:1811.08266v1 TeX source; publisher PDF not opened): https://doi.org/10.1098/rsta.2017.0426 and https://arxiv.org/abs/1811.08266
  - S. Fleischer and A. Knauf (2019), Improbability of Collisions in n-Body Systems, Arch. Ration. Mech. Anal. 234(3), 1007-1039 (opened arXiv:1802.08564v1 TeX source; publisher PDF not opened): https://doi.org/10.1007/s00205-019-01406-4 and https://arxiv.org/abs/1802.08564
  - G. Huang and J. Xue (2023), Super-hyperbolic orbits and non-collision singularities in a four-body problem (opened arXiv:2302.12410v1 TeX source; context only, Sec. 1.3, paragraph before Conjecture 3): https://arxiv.org/abs/2302.12410
Tools used: <PLACEHOLDER: AI agents, models, and software used>
AI trajectory: <PLACEHOLDER: link or path to redacted trajectory>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | optional profile link (homepage or ORCID) | optional GitHub handle | solver>
Notes: This is a partial result because the authoritative statement covers all N >= 4 and both measure zero and meagreness remain open for N >= 5 (and planar d = 2 is not covered, as L . u_hat vanishes identically there; for N >= 5 a fifth particle can carry angular momentum along u_hat). The proof relies on two published external results: Knauf (2018, Section 1 main Theorem; plus Theorem 2.6 only for the corollary U = NAV = S union NC) and Fleischer-Knauf (2019, Theorem 2.5); no unrefereed preprint is used as a mathematical input. Only arXiv TeX sources were opened, not publisher PDFs; Crossref filter=updates: returned 0 for both DOIs on 2026-12-23. The 2021 CDM manuscript link in the catalog returned HTTP 403 and was not accessed. All algebraic identities, Jacobi determinants, definite integrals, and explicit rational and mass-ratio inequalities are verified offline in verify.py (Python 3.13.18, SymPy 1.14.0, exact arithmetic, no floating-point literals or float calls in verify.py; 865 exact checks, output in check_output.txt); verify.py is not a formal proof-assistant check of the analytic or topological arguments.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
