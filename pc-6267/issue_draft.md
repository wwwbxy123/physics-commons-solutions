Title: [PC-6267] Solution: Partial result — interior symplectomorphism for global non-Brjuno and local Diophantine (n=2), Anosov-Katok limits (all n>=2), and toric domains

Problem: PC-6267 Symplectomorphism between interiors of star-shaped Reeb pseudo-rotation domains and action-matched ellipsoids (https://openrsi.foundation/openrsi-physics/#commons/p/PC-6267)
Result: We prove five affirmative partial results for PC-6267 (all load-bearing external inputs refereed). (1) For n=1, W is symplectomorphic to E(A_1). (2) For n=2, every smooth compact strictly star-shaped W in C^2 with exactly two prime closed Reeb orbits of actions A_1 < A_2 (so Delta_1/Delta_2 = A_1/A_2) and non-Brjuno ratio rho = A_1/A_2 (sum (log q_{m+1})/q_m = infinity, a dense G_delta in (0,1)) satisfies int W ~= int E(A_1, A_2), with alpha_W a C^infty-limit of Besse contact forms and in the C^0-closure of Cont^+(S^3, xi_st) . eps_{A_1,A_2}; the same holds for Liouville rho if ||d phi^t|| <= C(1+|t|)^d (Cor. 2a). (3) For n=2 and A_1/A_2 in DC(sigma, tau) (tau > 1), any two-orbit W with alpha_W (up to Cont^+) sufficiently C^s-close to eps_A and A_1'/A_2' in DC(sigma, tau) has boundary strictly contactomorphic to dE(A'), so W ~= E(A'). (4) For all n >= 2, a dimension-free criterion yields int W ~= int E(A) for C^0-limits of phi_j^* eps_{A^{(j)}} with summable step-isotopy conformal and action defects, giving strictly convex PC-6267 domains arbitrarily C^infty-close to any E(A_0) with Liouville ratios and a dense Reeb orbit (W !~= E(A), int W ~= int E(A); n=2 is due to ABE25). (5) For all n >= 1, every T^n-invariant W with finitely many prime orbits is linearly symplectomorphic to E(A).
Which open part does this address?: Partial progress on both questions of PC-6267: settles n=1, the global non-Brjuno (and polynomial-growth Liouville) and local Diophantine regimes in n=2, summably isotopy-controlled (including Anosov-Katok) limits in all n >= 2, and toric domains in all n >= 1. Still open: general Brjuno ratios in n=2 (global Diophantine, and Brjuno Liouville without polynomial derivative growth), general domains in n >= 3 outside Theorem 4 and Proposition 5, and whether int W ~= int E(A) depends on Diophantine vs. Liouville properties (whereas closed-domain W ~= E(A) does depend on arithmetic).
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: public repository or gist URL containing README.md, proof.md, verify.py, check_output.txt, log.md>
Sources used:
- [CGG24] https://arxiv.org/abs/2410.13093v4 (problem source)
- [ABE25] https://arxiv.org/abs/2312.07363v1 | https://doi.org/10.1215/00127094-2024-0066 (prior n=2 Anosov-Katok result and exhaustion)
- [AFLXZ20] https://arxiv.org/abs/1509.06906v1 | https://doi.org/10.1007/s00222-019-00937-7 (Thm. C, Lem. 3.1)
- [CGHHL23] https://arxiv.org/abs/2102.04970v4 | https://doi.org/10.2140/gt.2023.27.3801 (Thm. 1.2, Cor. 1.3, Thm. 1.5, Sec. 5)
- [FH25] https://arxiv.org/abs/2106.12512v3 | https://doi.org/10.24033/asens.2620 (Def. 1.6, Prop. 2.8)
- [MR23] https://arxiv.org/abs/2012.05389v2 | https://doi.org/10.1090/tran/8836 (Thm. 1.1)
- [CGM20] https://arxiv.org/abs/1901.10617v3 | https://doi.org/10.4171/cmh/493 (Thms. 1.5, 4.4)
- [Edt24] https://arxiv.org/abs/2206.07847v2 | https://doi.org/10.1007/s00039-024-00689-4 (Thm. 3.9, Gromov-McDuff)
- [McD09] https://arxiv.org/abs/0801.4665v3 | https://doi.org/10.1112/jtopol/jtn031 (Cor. 1.6(i))
- [McD15] https://arxiv.org/abs/1305.0230v3 | https://doi.org/10.1112/jtopol/jtv022 (erratum, Case (II))
- [MO15] https://arxiv.org/abs/1309.6425v2 | https://doi.org/10.2140/agt.2015.15.231 (Thm. 1.2.12)
- [FK09] https://doi.org/10.24033/asens.2093 (Cor. 1)
- [BZ25] https://arxiv.org/abs/2301.04486v2 | https://doi.org/10.3934/jmd.2025009 (context only)
- [CGG26] https://arxiv.org/abs/2611.17542v1 (unrefereed, context only)
- [CGGM26] https://arxiv.org/abs/2605.25965v1 (context only)
- [Eli92] https://doi.org/10.5802/aif.1288 (non-load-bearing Remark 2.1 only)
Tools used: <PLACEHOLDER: list AI agents, models, and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors: <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: Verification is expert review; verify.py checks only the explicit algebraic, differential-form, exponent, and numerical-inequality steps (no user-level floats; SymPy may use internal routines), not the cited external theorems. For [FK09] and [Eli92] the Numdam publisher PDFs were opened; for the other cited journal articles only the listed arXiv LaTeX sources were opened (plus the preprint PDF for [CGGM26]). Note that [FH25, Prop. 2.8] refers to Appendix C of arXiv:2106.12512v1 (not opened separately) for C^1-to-C^infty smoothing details. Crossref filter=updates returned 0 for all 13 cited DOIs on 2026-12-24; [McD15] is cited explicitly alongside [McD09]. In Theorem 3, delta depends on (sigma, tau, A). In [CGG24], 2n >= 4 is assumed and W_Delta omits pi; we follow PC-6267's E(A) (with pi) and also include n=1.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
