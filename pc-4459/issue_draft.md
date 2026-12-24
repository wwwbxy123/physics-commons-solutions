Title: [PC-4459] Solution: Large inner-binary eccentricity drift for all positive masses in the planar three-body problem

Problem: PC-4459 Large inner-binary eccentricity drift for arbitrary masses in the planar three-body problem - https://openrsi.foundation/openrsi-physics/#commons/p/PC-4459
Result: We answer PC-4459 affirmatively (Theorem 1.1 of proof.md): for all positive masses m_0, m_1, m_2 > 0 (including equal masses), any gravitational constant G > 0, any energy level H_0 < 0, any delta in (0, 1/2), and any prescribed hierarchy threshold R_min > 0, excursion threshold R_exc > 0, and tolerance eps_2 in (0, 1/2), every sufficiently large total angular momentum |Theta| >= Theta_* admits a complete, real-analytic, collision-free barycentric solution on all of R with e(t_0) < delta and e(t_1) > 1 - delta for some t_0 < t_1 (and limits e_- < delta, e_+ > 1 - delta as t -> -/+ infinity). Throughout R, the inner binary satisfies H_1 < 0, |H_1 - H_0| <= eps_2 |H_0|, delta/4 < e(t) < 1 - delta/4, and min(|X|, |q_2 - q_0|, |q_2 - q_1|)/a_in >= R_min, while body 2 satisfies |mu_2 h_{2,Kep}| <= eps_2 |H_0| and |e_2 - 1| <= eps_2, with parabolic-elliptic ends and finitely many single-apoapsis excursions reaching |X|/a_in >= R_exc. The self-contained proof computes the full-three-body two-focus exponentially small first harmonic via a canonical Levi-Civita 5-ODE, a complexified incoming angle, and a bent contour, combines it with wide-strip secular interpolation (error exp(-c J_0^3 log J_0)) and a three-candidate full-turn drift scheme, and glues long finite flights via a uniform two-point Neumann inverse and the Poincare-Miranda theorem.
Which open part does this address?: Whole problem
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL>
Sources used:
  - J. Paradela Diaz (2023), Unstable motions in the Three Body Problem, UPC PhD dissertation (PDF inspected): https://upcommons.upc.edu/server/api/core/bitstreams/c3cccef8-81ce-4054-a8c7-5e85ff8f3e64/content
  - M. Guardia, P. Martin, J. Paradela, T. M. Seara, arXiv:2207.14351v1 (unrefereed; arXiv TeX inspected): https://arxiv.org/abs/2207.14351v1
  - M. Guardia, J. Paradela, T. M. Seara, Ann. Sci. Ec. Norm. Super. (2025), DOI 10.24033/asens.2632, arXiv:2302.06973v2 (arXiv TeX inspected; publisher PDF not opened): https://arxiv.org/abs/2302.06973v2
  - A. Clarke, J. Fejoz, M. Guardia, Publ. Math. IHES 141 (2025), 1-98, DOI 10.1007/s10240-024-00151-z, arXiv:2210.11311v1 (arXiv abstract inspected; publisher PDF not opened): https://arxiv.org/abs/2210.11311v1
  - M. J. Capinski, M. Gidea, arXiv:2504.09273v3 (unrefereed; arXiv abstract inspected): https://arxiv.org/abs/2504.09273v3
  - M. Guardia, J. Paradela, arXiv:2512.02133v2 (unrefereed; arXiv TeX inspected): https://arxiv.org/abs/2512.02133v2
  - X. Hu, L. Wu, arXiv:2612.23487v2 (unrefereed; arXiv TeX inspected): https://arxiv.org/abs/2612.23487v2
  - X. Hu, L. Wu, Zenodo DOI 10.5281/zenodo.25247865 (unrefereed; Zenodo PDF inspected): https://zenodo.org/records/25247865
Tools used: <PLACEHOLDER: AI agents, models, and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: The proof is completely self-contained and does not invoke any unrefereed preprint as a black box; the restricted-problem preprints of Hu and Wu (arXiv:2612.23487v2 and Zenodo 10.5281/zenodo.25247865) provide the conceptual framework adapted here to m_2 > 0, and all estimates are proved from scratch. The threshold Theta_* and the number of passages K are non-explicit (asymptotic in large |Theta|), and the constructed solution is parabolic-elliptic as t -> -/+ infinity (with finitely many long nearly parabolic excursions between t_0 and t_1) rather than bounded or oscillatory. A standalone offline companion script verify.py (output in check_output.txt) checks the algebraic, differential, Laurent-series, constant, and sample-integral identities using exact rational arithmetic, SymPy, and certified python-flint arb/acb intervals; it does not formalize the analytic contraction or topological arguments in proof.md.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
