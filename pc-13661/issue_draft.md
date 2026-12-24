Title: [PC-13661] Solution: Linearized L^p instability, delta^{2/3}(log 1/delta)^{1/3} nonlinear L^infty amplification, and global L^2 / finite-time L^infty bounds

Problem: PC-13661 Supremum-norm Lyapunov stability of Arnold-stable planar Euler equilibria (https://openrsi.foundation/openrsi-physics/#commons/p/PC-13661)
Result: For every integer k >= 20, we construct a strictly Arnold-stable 2D Euler equilibrium (psi_* in C^{k+2,1/2}, F_* in C^{k,1/2}_loc(R), 0 < m <= F_*' <= M) on a bounded strictly convex domain with real-analytic boundary and prove via Rossby-wave WKB focusing on an isochronal band that for all delta in (0, delta_0], zero-mean C_c^{k-10} perturbations with ||omega_0 - omega_*||_{L^p} < delta (all p in [1, infty]) reach ||omega(T_delta) - omega_*||_{L^infty} >= c_0 delta^{2/3} (log(1/delta))^{1/3} and ||omega(T_delta) - omega_*||_{L^p} >= c_0 delta^{2/3 + 2/(3p)} (log(1/delta))^{(1-2/p)/3} (p in [2, infty)) at T_delta ~ delta^{-2/3} (log(1/delta))^{2/3}, plus L^p growth to c_0 delta^{3p/(2(p+1))} (log(1/delta))^{(2-p)/(2(p+1))} for p in [1, 2). Its linearized group satisfies ||e^{tL}||_{L^p -> L^p} >= c_0 t^{|1/2 - 1/p|} (and >= c_0 t^{1/2} on C(bar Omega)), giving a dense G_delta of unbounded orbits for all p != 2; thus p = 2 is the unique Lipschitz-stable L^p exponent. For every PC-13661 equilibrium (including non-uniform F' < 0, F in C^1), we prove global Lipschitz L^2 stability, ||omega(t) - omega_*||_{L^p} <= C_2 delta^{2/p} (p in [2, infty)), L^infty survival time eta / (3 K delta (1 + log(eta/delta))^{1/2}), and ||e^{tL}||_{L^infty -> L^infty} <= 1 + C_2 |t| (1 + log(1+|t|))^{1/2}.
Which open part does this address?: Partial progress on the main open question: refutes the linearized analogue in L^infty (and all L^p, p != 2), rules out every gamma-Holder nonlinear L^infty stability modulus with gamma >= 2/3, and proves general global L^2 and finite-time L^infty upper bounds. Full qualitative O(1) nonlinear L^infty stability or instability remains open.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public GitHub repository or gist>
Sources used:
- V. I. Yudovich (2003), Moscow Math. J. 3(2), 711-737, DOI 10.17323/1609-4514-2003-3-2-711-737 — https://www.math.purdue.edu/~eremenko/Pdf/yudovich2.pdf
- T. D. Drivas and T. M. Elgindi (2023), EMS Surv. Math. Sci. 10(1), 1-100, DOI 10.4171/emss/66, arXiv:2203.17221v2 (arXiv v2 TeX inspected) — https://arxiv.org/abs/2203.17221
- T. M. Elgindi (2025), arXiv:2511.16254v2 (unrefereed preprint, context only) — https://arxiv.org/abs/2511.16254
- T. M. Elgindi and Y. Huang (2026), arXiv:2604.12962v2 (unrefereed preprint, context only) — https://arxiv.org/abs/2604.12962
- G. Wang (2022), Trans. Amer. Math. Soc. 375(7), 5071-5095, DOI 10.1090/tran/8652, arXiv:2107.00217v2 (abstract and Crossref metadata only, context only) — https://arxiv.org/abs/2107.00217
- F. Pusateri and K. Widmayer (2018), Anal. PDE 11(7), 1587-1624, DOI 10.2140/apde.2018.11.1587, arXiv:1610.03479v1 (abstract and Crossref metadata only, context only) — https://arxiv.org/abs/1610.03479
Tools used: <PLACEHOLDER: AI agents, models, and other software used (e.g., Python 3.13.18, SymPy 1.14.0)>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: Full qualitative L^infty Lyapunov stability (whether a modulus weaker than delta^{2/3} holds, or whether O(1) instability occurs as delta -> 0+) remains open, as do the gaps between delta^{2/3 + 2/(3p)} (log(1/delta))^{(1-2/p)/3} and delta^{2/p} (p > 2), between t^{1/2} and t (1 + log(1+t))^{1/2} for the linearized L^infty norm, and extensions of Theorem 1 to the unit disk or C^infty equilibria. In Theorem 2, the range of psi_* is read as the compact interval psi_*(bar Omega); Theorem 1 holds with F_*' bounded away from 0 on all of R. No unrefereed preprint is load-bearing; for Drivas-Elgindi (2023), theorem numbers follow the arXiv v2 TeX source (publisher PDF not inspected). An offline exact symbolic/rational script (verify.py) checks the algebraic identities, rational bounds, order-2 WKB cancellation, integrals, and exponents; its output is in check_output.txt.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
