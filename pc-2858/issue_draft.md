Title: [PC-2858] Solution: Unconditional uniqueness of the maximal-entropy measure for separated, slowly recurrent, and sub-adapted birational surface maps

Problem: PC-2858 Uniqueness of the entropy-maximizing measure for birational surface maps (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2858)

Result: For any smooth connected complex projective surface X and algebraically stable birational self-map f with lambda_1 > 1, we prove unconditionally (without unrefereed preprints, Pesin theory, or symbolic coding) that under the Bedford-Diller condition (BD), every ergodic nu != mu on X_0 has finite-scale entropy deficit at least (log lambda_1)/(100 log log(1/delta)), and the Green measure mu = T^+ ^ T^- is the unique invariant probability measure of entropy log lambda_1 with liminf_{t->inf} t nu(B(I, e^{-t})) = 0 and int psi_I^2 d nu < inf for I = I(f) or I(f^{-1}), where psi_I = log(2 + log^+(1/d(x, I))) (covering all adapted measures, and applying to number-field maps on a (BD) model). We prove unrestricted uniqueness among all invariant probability measures under one-sided uniform separation (inf_{j>=0} d(f^j(I(f^{-1})), I(f)) > 0 or its f^{-1} analogue, with explicit tail bounds) and under d(f^j(p), I(f)) >= exp(-C_0 (j+1)^A) (p in I(f^{-1}), j >= 0) with d(f^j(p), p) >= exp(-exp(C_1 j^theta)) (j >= 1, 0 < theta < 1/2) or attracting-basin capture, covering regular birational, two-sided super-saddle, and separated or slowly recurrent Favre and Diller-Guedj maps. Full uniqueness remains open in general; an explicit Liouville Diller-Guedj map (after DG09/DDG10b/DDG11) has a non-adapted maximal-entropy measure.

Which open part does this address?: The open uniqueness question for arbitrary (including non-adapted) invariant probability measures of entropy log lambda_1, as well as the catalog entry point (adaptedness/uniqueness for specific classes extending well past Henon-type maps) and the auxiliary question of whether a maximal-entropy measure can fail to be adapted. It also gives an unconditional proof of uniqueness among adapted (and strictly sub-adapted) measures for all Bedford-Diller maps without relying on the unrefereed 2026 preprints arXiv:2610.28617 and arXiv:2611.32875.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: public GitHub repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- Bedford and Diller (2005), Duke Math. J. 128(2), 331-368, DOI 10.1215/s0012-7094-04-12824-6 (arXiv PDF math/0310002v1): https://arxiv.org/abs/math/0310002
- Buff (2011), Ann. Fac. Sci. Toulouse Math. (6) 20(1), 203-214, DOI 10.5802/afst.1290 (Numdam publisher PDF, context only): https://www.numdam.org/item/AFST_2011_6_20_1_203_0.pdf
- De Thelin and Dinh (2012), Adv. Math. 229(5), 2640-2655, DOI 10.1016/j.aim.2012.01.014 (arXiv PDF 1009.5796v1): https://arxiv.org/abs/1009.5796
- De Thelin and Vigny (2024), preprint (arXiv PDF 2402.01178v1, context only): https://arxiv.org/abs/2402.01178
- Diller, Dujardin, and Guedj (2010), Indiana Univ. Math. J. 59(2), 521-562, DOI 10.1512/iumj.2010.59.4023 (arXiv PDF 0803.0955v3): https://arxiv.org/abs/0803.0955
- Diller, Dujardin, and Guedj (2010), Ann. Sci. Ec. Norm. Super. (4) 43(2), 235-278, DOI 10.24033/asens.2120 (Numdam publisher PDF): https://www.numdam.org/item/ASENS_2010_4_43_2_235_0.pdf
- Diller, Dujardin, and Guedj (2011), Comment. Math. Helv. 86(2), 277-316, DOI 10.4171/cmh/224 (arXiv PDF 0805.3842v2): https://arxiv.org/abs/0805.3842
- Diller and Guedj (2009), Trans. Amer. Math. Soc. 361(9), 4783-4805, DOI 10.1090/s0002-9947-09-04740-0 (arXiv PDF math/0601216v2): https://arxiv.org/abs/math/0601216
- Dinh, Nguyen, and Truong (2017), Bull. Lond. Math. Soc. 49(6), 947-964, DOI 10.1112/blms.12082 (arXiv PDF 1601.03910v1, context only): https://arxiv.org/abs/1601.03910
- Dinh and Sibony (2005), J. Funct. Anal. 222(1), 202-216, DOI 10.1016/j.jfa.2004.07.018 (arXiv PDF math/0406367v2): https://arxiv.org/abs/math/0406367
- Dinh and Sibony (2005), Ann. of Math. (2) 161(3), 1637-1644, DOI 10.4007/annals.2005.161.1637 (arXiv PDF math/0303271v2): https://arxiv.org/abs/math/0303271
- Dinh and Sibony (2010), J. Algebraic Geom. 19(3), 473-529, DOI 10.1090/s1056-3911-10-00549-7 (arXiv PDF 0804.0860v1): https://arxiv.org/abs/0804.0860
- Dujardin (2006), Duke Math. J. 131(2), 219-247, DOI 10.1215/s0012-7094-06-13122-8 (arXiv PDF math/0409557v2): https://arxiv.org/abs/math/0409557
- Dujardin (2023), ICM 2022, 3460-3482, DOI 10.4171/icm2022/60 (arXiv PDF 2109.04185v2): https://arxiv.org/abs/2109.04185
- Gauthier and Vigny (2025), J. Anal. Math. 157(2), 537-558, DOI 10.1007/s11854-025-0401-4 (author preprint PDF, context only): https://perso.pages.math.cnrs.fr/users/thomas.gauthier/Birational-v3.pdf
- Jonsson and Reschke (2018), J. Reine Angew. Math. 744, 275-297, DOI 10.1515/crelle-2015-0113 (arXiv PDF 1505.03559v2): https://arxiv.org/abs/1505.03559
- Li (2026), unrefereed preprint (arXiv PDF 2611.32875v1, context only): https://arxiv.org/abs/2611.32875
- Lima, Obata, and Poletti (2026), J. Eur. Math. Soc. (online first), DOI 10.4171/jems/1767 (arXiv PDF 2405.04676v2, context only): https://arxiv.org/abs/2405.04676
- Luo and Zhou (2026), unrefereed preprint (arXiv PDF 2610.28617v2, context only): https://arxiv.org/abs/2610.28617
- Vigny (2015), Math. Ann. 362(3-4), 1033-1054, DOI 10.1007/s00208-014-1131-6 (arXiv PDF 1304.6955v1, context only): https://arxiv.org/abs/1304.6955

Tools used: <PLACEHOLDER: list AI agents/models and software used, e.g., Python 3.13.18, SymPy 1.14.0, pdfTeX>

AI trajectory: <PLACEHOLDER: link to redacted trajectory or 'not applicable'>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>

Notes: This is strictly a partial result; see proof.md Section 6 for the exact remaining open regimes (general (BD) maps without (SE) against arbitrary non-adapted measures, (SE) maps with extreme self-return or mixed non-attracting periodic and recurrent indeterminacy points, maps violating (BD), and model-dependence of adaptedness). None of the proofs relies on unrefereed preprints. Proposition 1.4 (existence of a non-adapted maximal-entropy measure) is attributed to DG09, DDG11, and DDG10b, not claimed as a new phenomenon; we provide an explicit verified Liouville parameter. For published works where only the arXiv/author preprint PDF was opened (all except DDG10b and Buf11), theorem numbering refers to the cited preprint version; Crossref filter=updates: returned 0 updates for all 17 cited published DOIs on 2026-12-24. Live OpenAlex and Semantic Scholar queries returned HTTP 429 during the prior-art check (not bypassed); earlier OpenAlex citation snapshots for 2610.28617, 2611.32875, and 2109.04185 plus live Crossref, Palomar, Zenodo, LeftToSolve, mathpreprints.org, Hexagon, aiXiv, and GitHub checks found no prior resolution or competing submission for PC-2858. The standalone script verify.py checks the exact algebraic, differential-form, combinatorial, and example computations (313,181 checks passed, byte-identical across 4 runs); the main analytical proof in proof.md requires expert review.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
