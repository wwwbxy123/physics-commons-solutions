# [PC-2759] Solution: Supergravity identities, conditional scaling analysis, and explicit smooth-orientifold data for the Berg–Haack–Pajer conjecture

Problem: PC-2759 — Berg-Haack-Pajer conjecture for one-loop string corrections to Calabi-Yau Kahler potentials (https://openrsi.foundation/openrsi-physics/#commons/p/PC-2759)

Result: We present a partial, conditional analysis of the Berg-Haack-Pajer (BHP) conjecture in 4D two-derivative N=1 type IIB supergravity, without a smooth Calabi-Yau string-amplitude computation (Theorem 2 restates Weyl-rescaling power counting of an assumed string-frame action, as in arXiv:2204.06009, leaving all smooth-orientifold Wilson coefficients undetermined). Assuming shift-symmetric, parity-even kinetic terms (A1) and a perturbative flux superpotential near a GKP locus (A8), we extend Haack-Kang (arXiv:1805.00817) to non-diagonal tree-level Kahler metrics via a Lie-derivative decomposition, evaluate the Cicoli-Conlon-Quevedo (arXiv:0708.1873) linearized no-scale operator on general logarithmic terms, restore off-diagonal cross-terms and `delta K^(2)` sensitivity in `delta V_2` via a translation identity, prove exact `(S, U)` decoupling at four-cycle degree `-1` with complex heavy-modulus shifts, and give an `O(eps)` mixed-curvature criterion. We also record explicit topological, metric, and conditional EFT data (assuming localized one-loop `R_8^2` and the BHP winding selection rule, (A4)-(A7)) on resolved `T^6/Z_3 / I_6` and `P^4_{[1,1,2,2,6]}[12] / (z_5 -> -z_5)` (with `c_0(U, Ubar)`, `C_0`, `C_i`, and winding coefficients undetermined), plus toroidal checks and a toric audit of `hep-th/0609014v2` Appendix D.1.

Which open part does this address?: Only the convention-pinned 4D N=1 supergravity / chiral-coordinate and Kahler-metric identities, conditional Weyl-rescaling and smooth-geometry organization (explicitly separating proved statements from assumed inputs), and explicit geometric data plus conditional EFT evaluations (with undetermined Wilson coefficients) on two smooth orientifolds. A first-principles string-perturbation-theory derivation of the BHP scalings and brane conditions (including confirming localized one-loop `R_8^2`, `R_8^4`, `R_6^3` operators and both directions of the winding selection rule), the higher-order `delta K^(2)` completion, and the numerical/complex-structure-dependent coefficients on any smooth non-toroidal orientifold remain open.

Earlier submissions this builds on: None.

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to uploaded submission archive containing the submission files>

Sources used:
- https://arxiv.org/abs/hep-th/0105097 (opened arXiv:hep-th/0105097v2 PDF; https://doi.org/10.1103/PhysRevD.66.106006)
- https://arxiv.org/abs/hep-th/0204254 (opened arXiv:hep-th/0204254v3 PDF; https://doi.org/10.1088/1126-6708/2002/06/060)
- https://arxiv.org/abs/hep-th/0502058 (opened arXiv:hep-th/0502058v2 PDF; https://doi.org/10.1088/1126-6708/2005/03/007)
- https://arxiv.org/abs/hep-th/0507131 (opened arXiv:hep-th/0507131v3 PDF; https://doi.org/10.1016/j.physletb.2005.08.024)
- https://arxiv.org/abs/hep-th/0508043 (opened arXiv:hep-th/0508043v2 PDF; https://doi.org/10.1088/1126-6708/2005/11/030)
- https://arxiv.org/abs/hep-th/0609014 (opened arXiv:hep-th/0609014v2 PDF; https://doi.org/10.4310/ATMP.2008.v12.n1.a2)
- https://arxiv.org/abs/0704.0737 (opened arXiv:0704.0737v2 PDF; https://doi.org/10.1088/1126-6708/2007/09/031)
- https://arxiv.org/abs/0708.1873 (opened arXiv:0708.1873v4 PDF; https://doi.org/10.1088/1126-6708/2008/01/052)
- https://arxiv.org/abs/1312.1376 (opened arXiv:1312.1376v1 PDF; https://doi.org/10.1016/j.nuclphysb.2015.12.011)
- https://arxiv.org/abs/1407.0027 (opened arXiv:1407.0027v2 PDF; https://doi.org/10.1007/JHEP12(2014)077)
- https://arxiv.org/abs/1506.06756 (opened arXiv:1506.06756v2 PDF; https://doi.org/10.1007/JHEP10(2015)050)
- https://arxiv.org/abs/1511.03957 (opened arXiv:1511.03957v2 PDF; https://doi.org/10.1007/JHEP02(2016)160)
- https://arxiv.org/abs/1805.00817 (opened arXiv:1805.00817v2 PDF; https://doi.org/10.1007/JHEP08(2018)019)
- https://arxiv.org/abs/1909.10525 (opened arXiv:1909.10525v2 PDF; https://doi.org/10.1007/JHEP01(2020)149)
- https://arxiv.org/abs/2204.06009 (opened arXiv:2204.06009v3 PDF; https://doi.org/10.1007/JHEP09(2022)091)
- https://arxiv.org/abs/2403.04831 (opened arXiv:2403.04831v2 PDF; https://doi.org/10.1007/JHEP07(2024)289)
- https://arxiv.org/abs/2406.13751 (opened arXiv:2406.13751v2 PDF; https://doi.org/10.1103/PhysRevD.111.086015)
- https://arxiv.org/abs/2603.13470 (opened arXiv:2603.13470v1 PDF; https://doi.org/10.1103/ypyx-mg6r)
- https://arxiv.org/abs/2604.16281 (opened arXiv:2604.16281v1 PDF; https://doi.org/10.1007/s10714-026-03538-x)
- https://arxiv.org/abs/2608.00376 (opened arXiv:2608.00376v3 PDF; https://doi.org/10.1007/JHEP11(2026)151)

Tools used:
- Verification (`verify.py`): Python 3.13.18 (stdlib `fractions.Fraction`), SymPy 1.14.0 (with `python-flint` active as `GROUND_TYPES`), python-flint 0.9.0 (`arb` 50-digit certified ball arithmetic).
- Exploratory symbolic checks, literature retrieval, and document validation (not imported by `verify.py`): exploratory Python 3.13.18 scripts using SymPy 1.14.0, python-flint 0.9.0, and Python stdlib modules (`ast`, `collections`, `datetime`, `hashlib`, `json`, `os`, `pathlib`, `re`, `shutil`, `subprocess`, `sys`, `time`, `unicodedata`, `urllib.parse`, `urllib.request`), GitHub CLI `gh` 2.46.0 (read-only issue search), Poppler `pdftotext` 26.07.0 (primary-source literature extraction), `pdfTeX` 3.141592653-2.6-1.40.29 / TeX Live 2026 (`pdflatex`, 2-pass LaTeX compilation of all four Markdown files), and web search plus Crossref, INSPIRE-HEP, and arXiv abstract-page metadata checks.
- <PLACEHOLDER: AI assistant / model details and human review notes>

AI trajectory: <PLACEHOLDER: link to or summary of AI-assisted work log>

Contributors: <PLACEHOLDER: contributor names and affiliations>

Notes:
- Proved vs. assumed (`proof.md` Sec. 1.2): Proved statements (P1)-(P6) cover Theorem 1 and Corollaries 1.1-1.2, the algebraic Weyl-rescaling exponent map of Theorem 2, the smooth-threefold geometric lemmas of Propositions 2.1-2.2, Theorem 3 and Proposition 3.4, the exact topological/metric data of Models A and B, and the toroidal checks plus `hep-th/0609014v2` App. D.1 audit. Assumed/imported inputs (A1)-(A8) explicitly flag the absence of a smooth-threefold string-amplitude calculation, the unconfirmed presence, `g_s` order, tensor contraction, and non-absorbability of localized one-loop `R_8^2`, `R_6`, `R_8^4`, and `R_6^3` operators (A4), both the "only if" and "if" directions of the local-tadpole/intersection-winding alternative (A5, which does not exclude singular divisors, single-stack loops, or general degree `-2` KK Casimir, `R_8^4`, or warping terms), the smooth-threefold extrapolation of the `arXiv:1909.10525v2` codimension-two logarithm (A6), the smooth-Weierstrass/Sen-limit and singular-orbifold scopes of imported results (A7), and the 4D EFT/GKP-locus/truncation assumptions including `delta K^(2) = 0` and no explicit flux vacuum (A8).
- Prior-art comparison and classification (`proof.md` Secs. 1.3-1.4, 23 rows): `proof.md` Sec. 1.3 compares explicitly with Cicoli-Conlon-Quevedo (`arXiv:0708.1873v4`, JHEP 01 (2008) 052) and Gao-Hebecker-Schreyer-Venken (`arXiv:2204.06009v3`, JHEP 09 (2022) 091). In Sec. 1.4: 6 rows are restatements of known/textbook results (Theorem 2, Prop. 2.1, Prop. 2.2(1), Prop. 2.2(2), Theorem 3(1) pure-power ENSS, Theorem 3(2) single-modulus gradient and diagonal sum); 5 rows are independent re-derivations / rigorous certifications of known results (Cor. 1.1 GKSW check, Cor. 1.2, Model A geometry and singular-orbifold `delta E`, Model B geometry and `chi(Y_4) = 19728`, Model C orbifold benchmarks); 8 rows are generalizations/refinements (Theorem 1(1), Theorem 1(2)-(3), Cor. 1.1 Eq. (4), Sec. 4 conditional synthesis, Theorem 3(1) logarithmic term, Theorem 3(2) translation identity / off-diagonal cross-terms / `delta K^(2)` term, Theorem 3(3) `(S, U)` expansion, Model B MPS/GKSW evaluations); and 4 rows are new (Prop. 3.4 mixed-curvature criterion, Model A 5-modulus slice and conditional EFT evaluation, Model B conditional `R_8^2` `delta V_2` / curvature witnesses / split-D7 genera `g = 2, 5, 109`, and the `hep-th/0609014v2` App. D.1 toric/Lefschetz audit).
- Sources and errata: All 20 entries in `Sources used:` are peer-reviewed journal publications, directly opened via their public arXiv PDF versions only (publisher-typeset PDFs were not opened), and all 20 are cited in non-table body prose of `proof.md`. Zero unrefereed preprints and zero unopened sources are cited. All 20 DOIs were checked via INSPIRE-HEP and Crossref (`filter=updates:`, 0 errata/retractions; `0708.1873v4` and `2204.06009v3` were freshly re-verified as latest arXiv versions on 2026-12-25).
- Companion verifier and corrections in this revision: The author-supplied standalone offline script `verify.py` (distinct from an official checking program) passes 231 exact boolean checks, recorded in `check_output.txt`. Relative to the prior revision, the Sec. 4 scaling table and `verify.py` Block 2 also correct the `chi_ws = +1, d_v = 0` operator label (`R_8^3` / `R_6^2`, not `R_6`) and the `arXiv:1909.10525v2` logarithm worldsheet order (`chi_ws = -1`, `g_s^(3/2)` for the orbifold genus-3/2 diagram; `chi_ws = +1`, `g_s^(-1/2)` for the extrapolated smooth-threefold case, rather than `chi_ws = 0`), and `proof.md` / `verify.py` add the `p = 3/2` `arXiv:1909.10525v2` Eq. (2.4) check, the general single-real-modulus stationary-value sign of Eq. (13) for `p` outside `{0, 1}`, and the closed-form proof of Prop. 3.4(2).

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
