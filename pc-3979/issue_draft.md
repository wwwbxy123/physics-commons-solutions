Title: [PC-3979] Solution: Global existence and uniqueness near the error-function layer for all fixed kappa > 0

Problem: PC-3979 Global Prandtl evolution near the error-function layer at fixed nonzero outer speed (https://openrsi.foundation/openrsi-physics/#commons/p/PC-3979)
Result: We answer PC-3979 in the affirmative: for every fixed kappa > 0 and tau > 0, with the explicit threshold eps_0(kappa, tau) = 10^{-7} tau^{3/2} / (1 + max(0, log(tau/kappa))), every real-valued compatible initial datum u_0 = kappa erf(y/2) + f_0 satisfying N(g_0) <= eps_0(kappa, tau) (without monotonicity, zero-mean, or L^1_x assumptions) yields a unique global solution of the 2D Prandtl equations on [0, infinity). The solution retains the full Gaussian weight exp(y^2 / (8(1+t))), stays real-analytic in x with radius at least (5/4) tau for all t >= 0 (with g(t) in X_{tau, 1/2}(t), ||g(t)||_{X_{tau, 1/2}} = O((1+t)^{-5/4}), and ||f(t)||_{L^infty} = O((1+t)^{-1-1/120})), lies in the weighted H^2_y class in L^2_loc([0, infinity)) and pointwise for every t > 0 (becoming a classical solution on (0, infinity) x R x [0, infinity), and in L^infty([0, T]) whenever g_0 lies in H_{2, 1, alpha}), and is unique on every [0, T) among solutions with any alpha in (0, 1/2] and any positive radius rho_0 on [0, T).
Which open part does this address?: Whole problem
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem (our standalone exact-arithmetic companion script verify.py reports "ALL CHECKS PASSED" for the algebraic/differential identities, exact integrals, explicit constant inequalities, and finite-dimensional Galerkin consistency checks; see check_output.txt)
Materials: <PLACEHOLDER: public permanent link to repository or gist containing proof.md, verify.py, check_output.txt, log.md, and README.md>
Sources used:
- M. Ignatova and V. Vicol (2016), Almost global existence for the Prandtl boundary layer equations, Arch. Ration. Mech. Anal. 220(2), 809-848, DOI 10.1007/s00205-015-0942-2, https://arxiv.org/abs/1502.04319 (v2)
- M. Paicu and P. Zhang (2021), Global existence and the decay of solutions to the Prandtl system with small analytic data, Arch. Ration. Mech. Anal. 241(1), 403-446, DOI 10.1007/s00205-021-01654-3, https://arxiv.org/abs/1911.03690 (v3)
- C. Wang, Y. Wang, and P. Zhang (2024), On the global small solution of 2-D Prandtl system with initial data in the optimal Gevrey class, Adv. Math. 440, 109517, DOI 10.1016/j.aim.2024.109517, https://arxiv.org/abs/2103.00681 (v1)
- Y. Maekawa and A. Mazzucato (2016), The Inviscid Limit and Boundary Layers for Navier-Stokes Flows, https://arxiv.org/abs/1610.05372 (v1)
- Z. Xin, L. Zhang, and J. Zhao (2022), Global Well-posedness and Regularity of Weak Solutions to the Prandtl's System, https://arxiv.org/abs/2203.08988
- N. Liu and P. Zhang (2023), Global stability of monotone shear flows for the 2-D Prandtl system in Sobolev spaces, Sci. Sin. Math., DOI 10.1360/ssm-2023-0011, https://doi.org/10.1360/ssm-2023-0011
- H. Jia, Z. Lei, and C. Yuan (2026), Global Well-posedness and Regularity of the Dynamical Prandtl Equation, https://arxiv.org/abs/2606.13134
Tools used: <PLACEHOLDER: tools, AI agents/models, and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or 'not applicable' for manual work>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: The proof in proof.md is completely self-contained and covers both readings of the weighted H^2_y class in Ignatova-Vicol (arXiv:1502.04319v2): the bounds (2.42)-(2.43) of Theorem 2.2 (with (2.38)) give g in L^2_loc([0, infinity); H_{2, 1, alpha/(1+t)}) for g_0 in X_{2 tau, 1/2}(0), while Definition 2.1 writes L^infty([0, T); H_{2, 1, alpha/(1+t)}). We establish L^2_loc([0, infinity)) and pointwise regularity for all t > 0 unconditionally, and L^infty([0, T]) for every T > 0 whenever g_0 is initially in H_{2, 1, alpha} (with no smallness on that norm). Uniqueness requires the competing solution's analyticity radius to be bounded below by a positive constant on each compact interval [0, T] (it may vanish as t -> infinity) and imposes no smallness on the competing solution. The proof uses x in R essentially (local integrability of |k|^{-2 sigma} at k = 0) and does not apply directly to periodic x in T or to kappa = 0; for 0 < eps <= 10^{-7} tau^{3/2}, the threshold allows kappa >= tau exp(1 - 10^{-7} tau^{3/2} / eps). Note that verify.py checks only the algebraic identities, exact integrals, explicit constant inequalities, and finite-dimensional Galerkin consistency checks; the infinite-dimensional PDE proof is in proof.md.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
