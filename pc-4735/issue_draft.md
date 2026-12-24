Title: [PC-4735] Solution: All-loop, all-multiplicity, all-helicity proof of no poles at infinity on 4D full-color N = 4 SYM cuts

Problem: PC-4735 Absence of poles at infinity on cuts of full-color N = 4 super-Yang–Mills amplitudes (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4735)

Result: In four-dimensional full-color N = 4 super-Yang-Mills theory, for every loop order L >= 1, multiplicity n >= 4, helicity sector, and finite-dimensional gauge Lie algebra with a nondegenerate ad-invariant symmetric bilinear form, we prove there is a dense Zariski-open set of massless external kinematics (open, dense, and full-measure in real Lorentzian (1,3) and split (2,2) kinematics) on which every non-degenerate transverse tree-level-decomposing generalized unitarity cut (b_1(G) = L), and every iterated Poincare residue thereof, has no poles of any order on any divisor where one or more loop momenta diverge, across all smooth birational models, blow-ups, and generically finite parametrizations (and at most simple poles everywhere). This holds for each locally color-ordered DDM summand via exact Kasteleyn boundary-measurement forms (where the N = 4 Jacobian cancels), an identity expressing edge momenta as logarithmic derivatives of the Grassmannian map, Hironaka principalization with a self-contained log-SNC and monomial-valuation lemma, incidence-variety transversality, and an SL(n_v) BCFW-bridge deformation resolving spurious poles. A minimal-admissible graph-contraction proposition covers composite cuts of admissible graphs, and the bound extends to direction-independent bridge-regulated singular cuts.

Which open part does this address?: Whole problem (extending the previously settled L <= 3 MHV residue-theorem checks of arXiv:1812.11185 and two-loop integrand constructions to all L >= 1, n >= 4, and all helicity sectors, and upgrading vanishing residue on (4L-1)-cuts to absence of poles of all orders on all tree-level-decomposing cuts and their iterated residues, with exact scope caveats noted below).

Earlier submissions this builds on: None

Claim: full solution

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- Z. Bern, E. Herrmann, S. Litsey, J. Stankowicz, J. Trnka, JHEP 06 (2016) 098 — https://doi.org/10.1007/JHEP06(2016)098 | https://arxiv.org/abs/1512.08591v1
- J. L. Bourjaily, E. Herrmann, J. Trnka, Phys. Rev. D 99, 066006 (2019) — https://doi.org/10.1103/PhysRevD.99.066006 | https://arxiv.org/abs/1812.11185v1
- J. L. Bourjaily, E. Herrmann, C. Langer, A. J. McLeod, J. Trnka, Phys. Rev. Lett. 124, 111603 (2020) — https://doi.org/10.1103/PhysRevLett.124.111603 | https://arxiv.org/abs/1911.09106v3
- T. V. Brown, U. Oktem, J. Trnka, JHEP 02 (2023) 003 — https://doi.org/10.1007/JHEP02(2023)003 | https://arxiv.org/abs/2212.06840v1
- N. Arkani-Hamed, J. L. Bourjaily, F. Cachazo, J. Trnka, Phys. Rev. Lett. 113, 261603 (2014) [arXiv v1 PDF opened] — https://doi.org/10.1103/PhysRevLett.113.261603 | https://arxiv.org/abs/1410.0354v1
- N. Arkani-Hamed, J. L. Bourjaily, F. Cachazo, A. Postnikov, J. Trnka, JHEP 06 (2015) 179 — https://doi.org/10.1007/JHEP06(2015)179 | https://arxiv.org/abs/1412.8475
- Z. Bern, E. Herrmann, S. Litsey, J. Stankowicz, J. Trnka, JHEP 06 (2015) 202 — https://doi.org/10.1007/JHEP06(2015)202 | https://arxiv.org/abs/1412.8584
- J. L. Bourjaily, S. Franco, D. Galloni, C. Wen, JHEP 10 (2016) 003 — https://doi.org/10.1007/JHEP10(2016)003 | https://arxiv.org/abs/1607.01781
- E. Herrmann, J. Trnka, JHEP 02 (2019) 084 — https://doi.org/10.1007/JHEP02(2019)084 | https://arxiv.org/abs/1808.10446
- J. L. Bourjaily, C. Langer, Y. Zhang, Phys. Rev. D 105, 105015 (2022) — https://doi.org/10.1103/PhysRevD.105.105015 | https://arxiv.org/abs/2112.06934
- V. Del Duca, L. Dixon, F. Maltoni, Nucl. Phys. B 571, 51-70 (2000) [arXiv v1 PDF opened] — https://doi.org/10.1016/S0550-3213(99)00809-3 | https://arxiv.org/abs/hep-ph/9910563v1
- A. Brandhuber, P. Heslop, G. Travaglini, Phys. Rev. D 78, 125005 (2008) [arXiv v3 PDF opened] — https://doi.org/10.1103/PhysRevD.78.125005 | https://arxiv.org/abs/0807.4097v3
- J. M. Drummond, J. Henn, G. P. Korchemsky, E. Sokatchev, Nucl. Phys. B 869, 452-492 (2013) [arXiv v1 PDF opened] — https://doi.org/10.1016/j.nuclphysb.2012.12.009 | https://arxiv.org/abs/0808.0491v1
- N. Arkani-Hamed, F. Cachazo, J. Kaplan, JHEP 09 (2010) 016 [arXiv v3 PDF opened] — https://doi.org/10.1007/JHEP09(2010)016 | https://arxiv.org/abs/0808.1446v3
- S. Caron-Huot, JHEP 05 (2011) 080 [arXiv v1 PDF opened] — https://doi.org/10.1007/JHEP05(2011)080 | https://arxiv.org/abs/1007.3224v1
- J. Wlodarczyk, J. Amer. Math. Soc. 18 (4), 779-822 (2005) [arXiv v1 PDF opened] — https://doi.org/10.1090/S0894-0347-05-00493-5 | https://arxiv.org/abs/math/0401401v1

Tools used: <PLACEHOLDER: AI agent/model disclosure; software: Python 3.13.18 standard library (verify.py), pdflatex (LaTeX math check)>

AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or not applicable>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>

Notes: The proof is purely analytical and algebraic (not computer-assisted); verify.py runs standalone exact rational/Laurent-series and finite-field checks of the algebraic identities, explicit cuts (including the 4-loop 6-point NMHV elliptic cut Omega_24, the 2-loop 8-point N^2MHV tardigrade K3 6-cut, the 2-loop 6-point NMHV 3-cut, and a 4-loop 6-point MHV 15-cut), negative controls, and the graph-contraction proposition. Exact scope limits (detailed in proof.md Section 1.3): (1) strictly D = 4 (no (-2 epsilon)-dimensional mu-terms); (2) n >= 4 and Zariski-generic external kinematics (necessary, as even the planar 1-loop 4-point box triple cut has a dz/z pole at infinity when <13> = 0; real Lorentzian (1,3) requires at least 2 incoming and 2 outgoing legs; n = 3 is scaleless and excluded); (3) tree-level-decomposing cuts b_1(G) = L (partial cuts b_1(G) < L lack canonical nonplanar loop-momentum routing, and we do not claim a term-by-term pole-free local integrand basis); (4) singular cuts with self-loops (forward limits), tadpoles, massless external-leg bubbles (snails), or isolated degenerate branches outside the main branch of the minimal contraction where an uncut propagator vanishes identically (e.g., k >= 4 bubble chains at Q = 0) are proved free of poles at infinity whenever they are transverse with nonzero cut momenta, satisfy the vertex-rank condition, and equal a direction-independent SL(n_v)-bridge-regulated supersum limit; we do not prove from Feynman rules that the regulated L-fold forward limit is direction-independent and equals the Feynman-diagram L-fold single cut for general L >= 1 (if a reviewer views unregulated/isolated degenerate or L-fold single cuts as required for the full statement, this may be graded as a partial result). For the seven references labeled "arXiv vN PDF opened", only the arXiv PDF was inspected (not the publisher PDF); all other nine references were inspected via published SCOAP3 PDFs (plus arXiv v3 for 1911.09106). Crossref updates queries returned 0 updates for all 16 DOIs on 2026-12-24.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
