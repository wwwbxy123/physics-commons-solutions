Title: [PC-1686] Solution: Partial result on planar N=4 sYM cross-loop UV relations (L>=7), symmetry-factor failure at L=7, and 6-loop N=8 SUGRA scalar obstruction

Problem: PC-1686 Cross-loop relations among vacuum integrals for leading ultraviolet divergences (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1686)
Result: In planar four-point N=4 sYM (assuming the D-dimensional uplift of the f-graph integrand, K4-freeness, and the triangle rule), we prove the leading-UV vacuum combination at D_c(L)=4+6/L satisfies V_L = 24 E(F^(L-2)) for all L>=3 (verified directly for L=3..9), and an exact m^2-regulated Laplacian IBP plus the exact identity E(F^(ell)) = Q(F^(ell-1)) (verified for ell=2..9, up to 120712 terms) yields V_L = (144(L-1)/L) M(F^(L-3)) for L=4..11 (10 terms at L=7, D_c=34/7). Pattern (i) holds for all L at steps L-L'<=2 (raw) and <=3 (reduced), and for all 1<=L'<L through L=9 (raw) and L=10 (reduced), yet is not IBP-basis-invariant: explicit no-triangle L=7 representations (both dt<=2 and dt<=1) break 7->6 proportionality in the sl(6)-IBP quotient. For (ii), M(F^(L-3)) has exact coefficients c = w_e c_f / |Aut| (giving c|Aut|=-2 on H_0 at L=7), and via rigorous Baikov maximal-cut independence of H_0 and H_rim at D=34/7 (certified arb bounds <c>_H2 < 4/27 < 4/25 < <c>_H1), (ii) fails at L=7 for all no-triangle dt<=1 monomial-x_ij^2 subsets and all 1- or 2-element HBP-sector bases among all 68 dt<=1 or all 22 dt<=2 no-triangle monomial HBP integrals; for 6-loop N=8 SUGRA at D_c=13/3, none of the 7 scalar weighted-girth>=4 graphs contains M_8.
Which open part does this address?: Planar (leading-colour) N=4 sYM at L=7 and higher loops (both (i) and (ii), including IBP-basis dependence of (i) and explicit basis-class exclusions for (ii)), plus a purely scalar obstruction for 6-loop N=8 SUGRA at D_c=13/3.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing proof.md, verify.py, data/, check_output.txt, README.md, and log.md>
Sources used:
  - Bern et al. (2018), Phys. Rev. D 98, 086021, https://arxiv.org/abs/1804.09311
  - Adamo et al. (2022), Snowmass White Paper, https://arxiv.org/abs/2204.06547
  - Bern et al. (2013), Phys. Rev. D 87, 025018, https://arxiv.org/abs/1210.7709
  - Bern et al. (2012), Phys. Rev. Lett. 109, 241602, https://arxiv.org/abs/1207.6666
  - Bourjaily et al. (2012), JHEP 03 (2012) 032, https://arxiv.org/abs/1112.6432
  - Eden et al. (2012), Nucl. Phys. B 862, 450-503, https://arxiv.org/abs/1201.5329
  - Bourjaily, Heslop, Tran (2016), Phys. Rev. Lett. 116, 191602, https://arxiv.org/abs/1512.07912
  - Bourjaily, Heslop, Tran (2016), JHEP 11 (2016) 125, https://arxiv.org/abs/1609.00007
  - Dennen, Huang (2011), JHEP 01 (2011) 140, https://arxiv.org/abs/1010.5874
  - Caron-Huot, Coronado (2022), JHEP 03 (2022) 151, https://arxiv.org/abs/2106.03892
  - He, Shi, Tang, Zhang (2025), JHEP 03 (2025) 192, https://arxiv.org/abs/2410.09859
  - Bourjaily, He, Shi, Tang (2025), Phys. Rev. D 112, 126029, https://arxiv.org/abs/2503.15593
Tools used: <PLACEHOLDER: list AI agents/models and software, e.g. Python 3.13.18, python-flint 0.9.0, g++>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: Claimed strictly as a partial result. Still open: 6-loop N=8 SUGRA with irreducible numerators (and its actual D_c(6)); 6-loop and higher subleading-colour N=4 sYM; whether (ii) at L=7 can hold in unrestricted bases (dt>=3, sector-redundant tuples, or non-monomial numerators); full-quotient independence of all 10 terms of M(F^(4)); all-ell proof of the dt=0,1 sectors of E(F^(ell))=Q(F^(ell-1)) for ell>=10 and all-L proof of (i) for larger steps; direct D-dimensional uplift outside the planar f-graph/DCI ansatz (especially L>=8); and a certified numerical evaluation of the 7-loop Euclidean 1/epsilon pole (in addition to proved nonvanishing in the sl(7)-IBP quotient). Only arXiv TeX/PDF and ancillary files were inspected (not publisher PDFs); Crossref filter=updates returned 0 for all 11 cited DOIs on 2026-12-23.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
