Title: [PC-6233] Solution: Bilocal Yangian obstructions, antipode-reflection and fused cylinder symmetries, and r <= 3 classification (partial result)

Problem: PC-6233 Survival of Yangian symmetry structure in non-planar N = 4 super-Yang-Mills on-shell functions — https://openrsi.foundation/openrsi-physics/#commons/p/PC-6233

Result: Away from collinear and boundary contact terms, we prove that for all n >= 4 a nonzero MHV or anti-MHV superfunction in the Parke-Taylor span admits a nontrivial sl(4|4)-equivariant bilocal (level-1) adjoint annihilator (even with color-matrix weights on a single diagram) iff it is a single planar Parke-Taylor factor, and in the BFGW G(3,6) catalog only planar Omega_1 (of 24 top-forms, covering printed and sign-corrected Omega_21) and f_1 (of 10 localized leading singularities) admit one, with planar-span subsets {Omega_1, Omega_7, Omega_8, Omega_23} and {f_1, f_2, f_3, f_4, f_6, f_7}. Conversely, we prove an n_cut-independent 63-component antipode-reflection Yangian identity for all (n-1)+1 cylinders (plus the exact n_B' >= 2 obstruction), all-s symmetric and antisymmetric fused transfer-matrix conservation on all cylinders (with s = 2 outside the fundamental transfer-matrix algebra on G(4,8) 5+3), and local plus parity-dual u = 1 monodromy vanishings (giving four r = 4 identities on Omega_9 and uniquely fixing Omega_{fan,n} on G(2,n)). At length r <= 3, nontrivial single-chain adjoint annihilator dimensions are 10 (PT_5), 5 (Omega_cyl), 6 (Omega_{fan,6}), 0 (Omega_Pasch, with no cylinder T_B law), and 12, 1, 3 for Omega_1, Omega_2, Omega_7 (0 for the other 21 G(3,6) top-forms).

Which open part does this address?: Both branches of the remaining open question (following the non-adjacent BCFW decompositions of Paranjape-Trnka-Zheng and the single-boundary/fundamental-cylinder constraints of Frassek-Meidinger): sharp obstructions to bilocal (level-1) and r <= 3 single-chain Yangian generators on non-planar on-shell functions, together with three new exact families of surviving Yangian-type symmetries and explicit demonstrations on genuinely non-planar examples (including Omega_2 and Omega_9, outside the planar span).

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: public repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, log.md, and issue_draft.md>

Sources used:
- J. L. Bourjaily, S. Franco, D. Galloni, C. Wen, "Stratifying on-shell cluster varieties: the geometry of non-planar on-shell diagrams," JHEP 10 (2016) 003 — https://doi.org/10.1007/JHEP10(2016)003 | https://arxiv.org/abs/1607.01781
- S. Paranjape, J. Trnka, M. Zheng, "Non-planar BCFW Grassmannian geometries," JHEP 12 (2022) 084 — https://doi.org/10.1007/JHEP12(2022)084 | https://arxiv.org/abs/2208.02262
- A. Lisitsyn, U. Oktem, M. Sherman-Bennett, J. Trnka, "Grassmannian geometries for non-planar on-shell diagrams," JHEP 11 (2026) 017 — https://doi.org/10.1007/JHEP11(2026)017 | https://arxiv.org/abs/2512.25005
- R. Frassek, D. Meidinger, "Yangian-type symmetries of non-planar leading singularities," JHEP 05 (2016) 110 — https://doi.org/10.1007/JHEP05(2016)110 | https://arxiv.org/abs/1603.00088
- N. Arkani-Hamed, J. L. Bourjaily, F. Cachazo, A. Postnikov, J. Trnka, "On-shell structures of MHV amplitudes beyond the planar limit," JHEP 06 (2015) 179 — https://doi.org/10.1007/JHEP06(2015)179 | https://arxiv.org/abs/1412.8475
- J. M. Drummond, J. M. Henn, J. Plefka, "Yangian symmetry of scattering amplitudes in N = 4 super Yang-Mills theory," JHEP 05 (2009) 046 — https://doi.org/10.1088/1126-6708/2009/05/046 | https://arxiv.org/abs/0902.2987v3
- J. M. Drummond, L. Ferro, "Yangians, Grassmannians and T-duality," JHEP 07 (2010) 027 — https://doi.org/10.1007/JHEP07(2010)027 | https://arxiv.org/abs/1001.3348v2
- J. M. Drummond, L. Ferro, "The Yangian origin of the Grassmannian integral," JHEP 12 (2010) 010 — https://doi.org/10.1007/JHEP12(2010)010 | https://arxiv.org/abs/1002.4622v2
- R. Frassek, N. Kanning, Y. Ko, M. Staudacher, "Bethe ansatz for Yangian invariants: Towards super Yang-Mills scattering amplitudes," Nucl. Phys. B 883 (2014) 373-424 — https://doi.org/10.1016/j.nuclphysb.2014.03.015 | https://arxiv.org/abs/1312.1693
- R. Frassek, D. Meidinger, D. Nandan, M. Wilhelm, "On-shell diagrams, Graßmannians and integrability for form factors," JHEP 01 (2016) 182 — https://doi.org/10.1007/JHEP01(2016)182 | https://arxiv.org/abs/1506.08192
- A. Lisitsyn, E. Pratt, M. Sherman-Bennett, J. Trnka, "A mathematical perspective on nonplanar on-shell forms," unrefereed preprint (2026; context only, not relied on in any proof) — https://arxiv.org/abs/2610.10041v1

Tools used: Python 3.13.18 (standard library only; verify.py imports only fractions, itertools, sys), pdftotext 26.07.0, pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026); AI agent and model: <PLACEHOLDER: AI agent and model name/version>

AI trajectory: <PLACEHOLDER: link or path to redacted AI trajectory, if provided>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>

Notes: Claimed as partial result because higher-order (r >= 4), disconnected r = 3 (e.g. T_{ij} J_l), and nonlocal/kinematic-coefficient operators, general G(k,n) with 3 <= k <= n - 3 outside the G(3,6) catalog, closed non-abelian adjoint algebras for n_B' >= 2 and higher genus or >= 3 boundaries, full left D-module ideal independence of Delta Q_5, (5+1) reflection tests on f_8/f_9/f_10, and collinear/boundary contact terms or full loop integrands remain open (see proof.md §6). Completeness of the G(3,6) catalog is conditional on the two conjectures of BFGW §2.4. The printed Omega_21 bridge shift in BFGW Appendix A (p. 21) has a sign slip (z = (b - Delta)/a vs (-b -+ Delta)/a); both versions are certified in verify.py. The standalone offline script verify.py passes 6,410 exact checks (int, Fraction, and F_p with p = 1000000007; no floats), reproduced byte-identically across 4 clean-directory replays (check_output.txt). For 0902.2987v3, 1001.3348v2, and 1002.4622v2, the arXiv PDFs (not publisher PDFs) were opened; the other 7 published papers were opened as published OA PDFs via SCOAP3; all 10 published DOIs showed 0 Crossref updates on 2026-12-24; 2610.10041v1 is unrefereed and cited for context only. Sibling repository issues 3907 (PC-180), 5106 (PC-6234), and 5160 (PC-5728) were left unopened.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
