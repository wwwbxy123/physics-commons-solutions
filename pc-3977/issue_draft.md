Title: [PC-3977] Solution: Unsteady O(nu^{1/2}) Euler-Prandtl expansion for real-analytic axisymmetric and helical pipe flows (partial result)

Problem: PC-3977 No-slip inviscid asymptotics for nonlinear symmetric pipe flows (https://openrsi.foundation/openrsi-physics/#commons/p/PC-3977)
Result: For 3D incompressible no-slip Navier-Stokes in a periodic circular pipe D_R x T_L (single-valued L-periodic pressure), we prove a partial result for axisymmetric (alpha = 0, with or without swirl) and helical (alpha = L/(2 pi)) divergence-free data u_0 vanishing on r = R. For every real-analytic u_0, on a nu-independent interval [0, T_*] (T_* = min(T, T_an) > 0; full [0, T] for small amplitude by scaling) and all nu in (0, nu_0], the unique Leray-Hopf solution satisfies ||u^nu - u^0 - theta^nu||_{L^inf_t L^2} <= C nu^{1/2} (hence o(nu^{1/4})), ||grad(u^nu - u^0 - theta^nu)||_{L^2_t L^2} <= C, and ||u^nu - u^0 - theta^nu||_{L^4_t L^inf} <= C nu^{1/4}, where theta^nu = chi(r) Theta(t, s, (R - r)/sqrt(nu)) e_perp and Theta solves a reduced 2D Prandtl system in s = (R/sqrt(R^2 + alpha^2))(z - alpha theta), with exact L^2 and dissipation limits and t^{5/4} onset constant (8(7 - 4 sqrt(2))/(15 sqrt(pi)))^{1/2}. For general H^k (k >= 4) data, d_z p^0|_{r=R} = 0 gives O(nu) convergence (Theta = 0), while d_z p^0|_{r=R} != 0 gives an unconditional nu^{1/3} lower bound (nu^{1/4} under O(nu^{1/2}) dissipation) and uniqueness/rigidity of any o(nu^{1/4}) corrector; explicit entire data in both classes realize sharp nu^{1/4} layers.
Which open part does this address?: Both symmetry classes (a) axisymmetric without swirl (and with swirl) and (b) helical, in the globally real-analytic regime on a short viscosity-independent interval [0, T_*] (and on any prescribed [0, T] for small-amplitude real-analytic data), plus the layer-free H^k case (d_z p^0|_{r=R} = 0), general H^k lower bounds and corrector rigidity, and explicit nontrivial examples in both classes. The full question remains open for general non-analytic H^k data with d_z p^0|_{r=R} != 0, for data analytic only in a collar near the wall, and for large real-analytic data on arbitrary intervals [0, T] exceeding T_*.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, log.md>
Sources used:
- [1] Y. Maekawa and A. Mazzucato (2018), Handbook of Mathematical Analysis in Mechanics of Viscous Fluids, pp. 781-828, https://doi.org/10.1007/978-3-319-13344-7_15 (preprint 2016: https://arxiv.org/abs/1610.05372)
- [2] G.-M. Gie, J. P. Kelliher, M. C. Lopes Filho, A. L. Mazzucato, and H. J. Nussenzveig Lopes (2019), Ann. Inst. H. Poincare C Anal. Non Lineaire 36(5), 1237-1280, https://doi.org/10.1016/j.anihpc.2018.11.006
- [3] V. Galbiati, A. Mazzucato, and R. Montalto (2026), https://arxiv.org/abs/2606.17629
- [4] M. Sammartino and R. E. Caflisch (1998), Comm. Math. Phys. 192(2), 433-461, https://doi.org/10.1007/s002200050304
- [5] M. Sammartino and R. E. Caflisch (1998), Comm. Math. Phys. 192(2), 463-491, https://doi.org/10.1007/s002200050305
- [6] C. Wang, Y. Wang, and Z. Zhang (2017), Arch. Ration. Mech. Anal. 224(2), 555-595, https://doi.org/10.1007/s00205-017-1083-6
- [7] T. T. Nguyen and T. T. Nguyen (2018), Arch. Ration. Mech. Anal. 230(3), 1103-1129, https://doi.org/10.1007/s00205-018-1266-9 (https://arxiv.org/abs/1712.05360)
- [8] M. Fei, T. Tao, and Z. Zhang (2018), J. Math. Pures Appl. 112, 170-229, https://doi.org/10.1016/j.matpur.2017.09.007 (https://arxiv.org/abs/1609.03778)
- [9] I. Kukavica, V. Vicol, and F. Wang (2020), Arch. Ration. Mech. Anal. 237(2), 779-827, https://doi.org/10.1007/s00205-020-01517-3 (https://arxiv.org/abs/1904.04983)
- [10] F. Wang (2020), SIAM J. Math. Anal. 52(4), 3520-3545, https://doi.org/10.1137/19m1296094 (https://arxiv.org/abs/1910.14449)
- [11] I. Kukavica, T. T. Nguyen, V. Vicol, and F. Wang (2022), J. Math. Fluid Mech. 24(2), art. 47, https://doi.org/10.1007/s00021-021-00645-4 (https://arxiv.org/abs/2107.03417)
- [12] C. Wang and Y. Wang (2020), J. Math. Fluid Mech. 22(1), art. 8, https://doi.org/10.1007/s00021-019-0471-0
- [13] C. W. Bardos, T. T. Nguyen, T. T. Nguyen, and E. S. Titi (2022), Kinet. Relat. Models 15(3), 317, https://doi.org/10.3934/krm.2022004 (https://arxiv.org/abs/2111.14782)
- [14] T. T. Nguyen and T. T. Nguyen (2024), Comm. Math. Phys. 405(2), art. 36, https://doi.org/10.1007/s00220-023-04876-6 (https://arxiv.org/abs/2201.07195)
- [15] X. Pan and C.-J. Xu (2022), https://arxiv.org/abs/2202.05969
- [16] Y. Guo, H. Li, X. Ma, and M. Zhang (2026), https://arxiv.org/abs/2611.02492
- [17] K. Abe (2018), https://arxiv.org/abs/1806.04811
- [18] J. Liu and Y. Zhao (2026), https://arxiv.org/abs/2612.08532
- [19] Q. Jiu, M. C. Lopes Filho, D. Niu, and H. J. Nussenzveig Lopes (2018), Physica D 376-377, 238-246, https://doi.org/10.1016/j.physd.2018.01.013 (https://arxiv.org/abs/1706.10012)
- [20] E. Grenier and T. T. Nguyen (2019), Ann. PDE 5(2), art. 18, https://doi.org/10.1007/s40818-019-0074-3 (https://arxiv.org/abs/1803.11024)
- [21] D. Bian and E. Grenier (2024), https://arxiv.org/abs/2401.15679
Tools used: <PLACEHOLDER: specify AI agents/models and software used (verification script uses Python 3.13.18, SymPy 1.14.0, python-flint 0.9.0)>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or 'not applicable'>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes:
- Conventions and scope: Pressures p^nu, p^0 are single-valued (L-periodic in z, no externally imposed mean axial pressure gradient), matching [1, Section 3.2]. Theorem 1 assumes a smooth Euler solution (u^0, p^0) in C^infty([0, T] x bar(Omega)) (as in the problem statement) and global real-analyticity of u_0 on bar(Omega) (not merely near the wall, which is the catalog's suggested entry point and remains open here); it does not assume higher-order t = 0 compatibility conditions. In class (b), the leading corrector vector profile Theta(t, s, y) e_perp(theta) has cylindrical components (0, -(alpha/Lambda) Theta, (R/Lambda) Theta) depending solely on (t, s, y). In Corollary 1, the Gaussian weight in y rescales to exp(M_0 y^2 / 8) (resp. exp(varepsilon y^2 / 8)), and the L^2/H^1/L^4_t L^inf bounds hold for nu in (0, M_0 nu_1] (resp. (0, varepsilon nu_0]). The L^2 and H^1 bounds (1.5)-(1.6) extend to all nu in (0, 1] by the Leray-Hopf energy inequality. The mixed-norm space L^4(0, T_*; L^inf(Omega)) is interpreted in the jointly measurable sense.
- Verification: PC-3977 is an expert-verified problem with no official checking program. The standalone offline script verify.py passes 1,712 exact/certified checks covering every algebraic identity, the exact 4-mode O(nu^{-1/2}) and O(1) Navier-Stokes residual cancellation in both classes (with negative tests omitting the centrifugal pressure corrector p^P or replacing kappa by 1), all explicit rational constants and combinatorial weight bounds, the exact short-time integral, and the explicit Bessel-series formulas (with certified 128-bit python-flint arb enclosures), recorded in check_output.txt.
- Sources note: References [1]-[21] are cited solely for problem context and prior work (none is load-bearing for any theorem in proof.md, which uses only standard PDE facts such as Sobolev embedding, stationary Stokes elliptic regularity, and Hermite functions). Full arXiv TeX sources were opened for [1, 8, 9, 10, 11], arXiv HTML sections/abstracts for [3, 16, 21], and arXiv/publisher/Crossref abstracts and metadata for the remaining entries (no internal theorem numbers quoted from abstract-only entries). All 15 published DOIs returned 0 updates on Crossref.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
