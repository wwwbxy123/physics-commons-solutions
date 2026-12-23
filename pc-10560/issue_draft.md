Title: [PC-10560] Solution: Yes — finite-temperature long-range entanglement in the anisotropic 3D hyperhoneycomb Kitaev model

Problem: PC-10560 Thermal long-range entanglement in the two-body 3D Kitaev model (https://openrsi.foundation/openrsi-physics/#commons/p/PC-10560)
Result: Yes. Setting k_B = 1, for J_z = 1 and any fixed 0 < J_x = J_y = eps <= 1/100 (e.g., (1/100, 1/100, 1), and by rescaling any J_z > 0 with J_x = J_y = eps J_z), the full spin Gibbs state of the Mandal-Surendran hyperhoneycomb Kitaev model on the periodic L x L x L torus (N = 4 L^3 spins) satisfies F(rho_{beta,L}, sigma) = O(L^{-infty}) and (1/2)||rho_{beta,L} - sigma||_1 = 1 - O(L^{-infty}) as L -> infty for every 0 < T < T_0(eps) = 7 eps^6 / (256 ln 3) (at eps = 1/100, T_0 > 2.48e-14), uniformly over T in (0, T_1] for each T_1 < T_0(eps) and over all classical mixtures sigma of states prepared from product spins by local unitary circuits of polylogarithmic depth (and even polylogarithmic gate range and arbitrary traced-out finite-dimensional local bosonic/qudit ancillas), with explicit finite-L bounds (Theorem 1, Corollary 1). The same obstruction holds with open boundary conditions on the unit-cell box {0, ..., L-1}^3 (in the unimodular x-basis) for every 0 < T < T_0^open(eps) = 7 eps^6 / (1024 ln 2) (at eps = 1/100, T_0^open > 9.86e-15; Theorem 2).
Which open part does this address?: Whole problem
Earlier submissions this builds on: None (note: related sibling issue https://github.com/OpenRSI-Foundation/physics-commons/issues/3123 addresses PC-10557 on weak local perturbations of the 3D fermionic toric code, not the two-body hyperhoneycomb Kitaev model; our proof is independent and self-contained).
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing proof.md, verify.py, check_output.txt, README.md, and log.md>
Sources used:
- S.-T. Zhou, M. Cheng, T. Rakovszky, C. von Keyserlingk, and T. D. Ellison, "Finite-Temperature Quantum Topological Order in Three Dimensions," Phys. Rev. Lett. 135, 040402 (2025), DOI: 10.1103/n9sq-8cxw, https://arxiv.org/abs/2503.02928 (v3)
- S. Mandal and N. Surendran, "Exactly solvable Kitaev model in three dimensions," Phys. Rev. B 79, 024426 (2009), DOI: 10.1103/PhysRevB.79.024426, https://arxiv.org/abs/0801.0229 (v2)
- Z. Li, D. Lee, and B. Yoshida, "How Much Entanglement Is Needed for Topological Codes and Mixed States with Anomalous Symmetry?," Phys. Rev. X 15, 021090 (2025), DOI: 10.1103/pw12-kdjx, https://arxiv.org/abs/2405.07970 (v3)
- A. Kitaev, "Anyons in an exactly solved model and beyond," Ann. Phys. 321, 2-111 (2006), DOI: 10.1016/j.aop.2005.10.005, https://arxiv.org/abs/cond-mat/0506438 (v3)
- M. Levin and X.-G. Wen, "Fermions, strings, and gauge fields in lattice spin models," Phys. Rev. B 67, 245316 (2003), DOI: 10.1103/PhysRevB.67.245316, https://arxiv.org/abs/cond-mat/0302460 (v2)
- J. Nasu, T. Kaji, K. Matsuura, M. Udagawa, and Y. Motome, "Finite-temperature phase transition to a quantum spin liquid in a three-dimensional Kitaev model on a hyperhoneycomb lattice," Phys. Rev. B 89, 115125 (2014), DOI: 10.1103/PhysRevB.89.115125, https://arxiv.org/abs/1309.3068 (v2)
Tools used: <PLACEHOLDER: AI agents/models and software used, e.g., Python 3 standard library for verify.py>
AI trajectory: <PLACEHOLDER: link or path to redacted session trajectory>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: The proof is completely self-contained, applies to the full untruncated two-body spin Gibbs state (including the exact physical-subspace gauge and global fermion-parity projection), and is accompanied by a standalone offline verifier (verify.py) using only exact integer and fractions.Fraction arithmetic (all 8 suites pass; output in check_output.txt). Scope limits: the result holds in the strongly anisotropic gapped regime 0 < eps <= 1/100 (chosen for a concise, hand-checkable bound rather than optimizing eps_0 or T_0), so T_0(eps) scales as eps^6 and is much smaller than J_z; it does not treat the isotropic gapless point J_x = J_y = J_z, the exact critical temperature, open boundaries that sever z-bonds, or perturbations breaking exact conservation of the 10-spin plaquette operators W_p. Physical fermionic ancillas are excluded from the SRE class, as in arXiv:2503.02928.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
