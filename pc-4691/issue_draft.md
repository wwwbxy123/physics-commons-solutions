Title: [PC-4691] Solution: C^1-generic coincidence of Milnor, statistical, and minimal attractors on closed surfaces (partial result)

Problem: PC-4691 Generic coincidence of Milnor, statistical and minimal attractors for smooth maps (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4691)
Result: We answer PC-4691 affirmatively for every closed smooth surface (dim M = 2, possibly disconnected or non-orientable) in the C^1 topology (r = 1). Specifically (Theorem 1.1), there exists a residual subset R of Diff^1(M), independent of the choice of normalized smooth volume m, such that for every f in R, A_min(f) = A_stat(f) = A_M(f) = cl(A_hyp(f)), where A_hyp(f) is the union of all transitive hyperbolic attractors of f (including all hyperbolic periodic sinks); moreover, every weak-* subsequential limit of (1/N) sum_{k=0}^{N-1} f_*^k m has support equal to cl(A_hyp(f)). This holds unconditionally, including when f has infinitely many sinks (without assuming sink basins have full measure or C^1-density of Axiom A). The main new tool is a weighted C^1 closing lemma for the Jacobian valid in all dimensions d >= 2 (Theorem 1.2), producing a hyperbolic periodic orbit with average log-Jacobian < c + delta near any non-periodic point in omega(y) whenever limsup (1/n) log J_{f^n}(y) <= c. We also prove cl(A_hyp(f)) subset A_min(f) generically for all d >= 2 (Proposition 3.3), and that when f in R has finitely many sinks, finitely many transitive hyperbolic attractors attract full m-measure (Corollary 1.3). The cases (dim M >= 3, r = 1) and (dim M >= 2, r >= 2) remain open.
Which open part does this address?: All closed smooth surfaces (dim M = 2) in the C^1 topology (r = 1), resolving the C^1-generic surface diffeomorphism case of PC-4691 (plus the weighted C^1 closing lemma and the lower inclusion cl(A_hyp(f)) subset A_min(f) for all dim M >= 2, r = 1). The remaining regimes (dim M >= 3, r = 1) and (dim M >= 2, integer r >= 2) are left open.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, log.md>
Sources used:
  - Yu. Ilyashenko (2008), Nonlinearity 21(7), T101-T107: https://doi.org/10.1088/0951-7715/21/7/t01 (catalog source; Crossref metadata only, full text closed-access and not opened)
  - T. Bakiev et al. (2025), Russian Math. Surveys 80(2), 345-357: https://doi.org/10.4213/rm10227e and https://www.mathnet.ru/php/archive.phtml?jrnid=rm&option_lang=eng&paperid=10227&wshow=paper
  - M. Foryś-Krawiec, J. Hantáková, M. Kowalewski, P. Oprocha (2026), arXiv:2511.09718v3: https://arxiv.org/abs/2511.09718
  - A. Okunev (2017), J. Dyn. Control Syst. 23(2), 421-433: https://doi.org/10.1007/s10883-016-9334-7 and https://arxiv.org/abs/1508.02132
  - C. Bonatti, S. Crovisier (2004), Invent. Math. 158(1), 33-104: https://doi.org/10.1007/s00222-004-0368-1 and https://arxiv.org/abs/math/0306383 (arXiv:math/0306383v1 opened)
  - S. Crovisier, D. Yang, J. Zhang (2020), Comm. Math. Phys. 375(1), 725-764: https://doi.org/10.1007/s00220-019-03668-1 and https://arxiv.org/abs/1811.12472 (arXiv:1811.12472v2 opened)
  - E. R. Pujals, M. Sambarino (2000), Ann. of Math. 151(3), 961-1023: https://doi.org/10.2307/121127 and https://arxiv.org/abs/math/0005303
  - E. R. Pujals, M. Sambarino (2009), Ann. of Math. 169(3), 675-740: https://doi.org/10.4007/annals.2009.169.675
  - F. Ledrappier (1984), Publ. Math. IHÉS 59, 163-188: https://doi.org/10.1007/bf02698772 and http://www.numdam.org/item/PMIHES_1984__59__163_0.pdf
  - C. Bonatti, L. J. Díaz, E. R. Pujals (2003), Ann. of Math. 158(2), 355-418: https://doi.org/10.4007/annals.2003.158.355
  - S. Crovisier (2013), Astérisque 354: https://doi.org/10.24033/ast.897 and https://arxiv.org/abs/0912.2896 (arXiv:0912.2896v1 opened)
  - Yu. Ilyashenko, A. Negut (2010), Nonlinearity 23(5), 1199-1219: https://doi.org/10.1088/0951-7715/23/5/010 and https://arxiv.org/abs/0901.0316
  - I. Shilin (2017), Moscow Math. J. 17(3), 511-553: https://doi.org/10.17323/1609-4514-2017-17-3-511-553 and https://arxiv.org/abs/1604.02437
  - R. Potrie (2014), Ergodic Theory Dynam. Systems 34(1), 236-262: https://doi.org/10.1017/etds.2012.124 and https://arxiv.org/abs/1106.3741
  - H. Qiu (2011), Comm. Math. Phys. 302(2), 345-357: https://doi.org/10.1007/s00220-010-1160-2 (Crossref metadata only; context only, not invoked)
  - V. Kleptsyn (2006), Ergodic Theory Dynam. Systems 26(3), 759-768: https://doi.org/10.1017/s0143385705000490 (Crossref metadata only; context only, not invoked)
  - C. Bonatti, S. S. Minkov, A. V. Okunev, I. S. Shilin (2020), Discrete Contin. Dyn. Syst. 40(1), 441-465: https://doi.org/10.3934/dcds.2020017 and https://arxiv.org/abs/1802.03977
Tools used: <PLACEHOLDER: AI agents, models, and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or 'not applicable'>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: This is a partial result: (dim M >= 3, r = 1) and (dim M >= 2, r >= 2) remain open, as discussed in Section 8.1 of proof.md. Both averaging conventions (k = 0..N-1 and k = 1..N) give identical attractors (Lemma 2.1). The four external theorems invoked are from Bonatti-Crovisier (2004, arXiv:math/0306383v1), Crovisier-Yang-Zhang (2020, arXiv:1811.12472v2), and Pujals-Sambarino (2000, 2009), alongside standard foundational theorems of hyperbolic dynamics and ergodic theory; for Bonatti-Crovisier (2004), Crovisier-Yang-Zhang (2020), and Crovisier (2013), theorem numbers refer to the opened arXiv versions (publisher PDFs were not opened). All 16 cited DOIs returned 0 Crossref updates/errata. The companion script verify.py (Python 3.10+ stdlib only, zero floats, 57,117 exact checks passing identically under -W error -I -B and -W error -I -B -O; see check_output.txt) verifies the explicit algebraic identities, numerical constants, matrix/norm inequalities, and combinatorial algorithms of proof.md, and is not a machine formalization of the full analytic/topological proof.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
