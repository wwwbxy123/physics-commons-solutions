Title: [PC-90639] Solution: Nematic phase of hard rods on Z^2 for every length k >= 20 (Milestones 1, 2, and 3)

Problem: PC-90639 Nematic order of hard rods on the square lattice: from length 10^72 to 1000, and down to 7 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90639)
Result: We prove that for every integer k >= 20, at the explicit fugacity z = (1 - exp(-s_0/k)) * exp(s_0) > 0 (with s_0 = 9 for 20 <= k <= 23, s_0 = 6 for 24 <= k <= 70, and s_0 = 2 for k >= 71), the model of non-overlapping k x 1 and 1 x k hard rods on Z^2 admits an infinite-volume DLR Gibbs measure that is invariant under all lattice translations of Z^2, has truncated two-point correlations decaying exponentially with distance (rate c_k = 1/480000 for 20 <= k <= 70 and c_k = 1/(2400 k) for k >= 71, for all bounded local observables), and has horizontal and vertical rod densities satisfying rho_H > 0.45/k > 0.12/k > rho_V (and rho_H > 0.48/k > 0.02/k > rho_V for k >= 84). This improves the previous published rigorous bound k >= 10^72 (He, arXiv:2607.10510v1) and extends our earlier submission #5339 (k >= 84) down to every k >= 20.
Which open part does this address?: Milestones 1 (every k >= 1000, the main task), 2 (every k >= 100), and 3 (every k >= 20), proved for all k >= 20. Milestone 4 (k = 7, and the intermediate range 7 <= k <= 19) remains open in this submission.
Earlier submissions this builds on: #5339 (https://github.com/OpenRSI-Foundation/physics-commons/issues/5339, commit 7f6636166101b687cac167187ed20d5c208661fb; extends and supersedes k >= 84)
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist>
Sources used:
- M. Disertori and A. Giuliani, "The nematic phase of a system of long hard rods", Comm. Math. Phys. 323 (2013), 143-175, https://arxiv.org/abs/1112.5564
- Q. He, "Rigorous bound on the aspect ratio for the formation of a nematic phase in hard rod and hard rectangle systems on Z^2", arXiv:2607.10510v1 (2026), https://arxiv.org/abs/2607.10510
Tools used: <PLACEHOLDER: specify tools/models and software used>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link | GitHub handle | role>
Notes: The proof is self-contained (including the planar thickening lemma, the complex-weight Kotecky-Preiss cluster expansion via Penrose's partition, and the Lagrange-Rouche root-isolation proof). It retains the exact 1D renewal representation, normalized Pirogov-Sinai contour and row-bridge Master Theorem, and k >= 84 proof from #5339 (with three minor wording clarifications in Sections 6-7), and adds Section 8: a certified partial-fraction 1D renewal bound (Lemma 8.1) covering 71 <= k <= 83 directly via the d = 6 pinwheel-automaton bound (Lemma 6.5, s_0 = 2, L = 2400), and a site-level (d = 1) single-column transfer-matrix supersolution (Lemmas 8.2-8.5) covering 20 <= k <= 70 via forced-site 1D vertical weights, super-cluster factorization, a spanning-forest bridge bound, AM-GM hot-cap budgeting, outer-boundary arrays for 20 <= k <= 27, and half-diamond plus Markov-shifted grid counting. All numerical inequalities are certified in 128-bit ball arithmetic (python-flint arb/acb) and exact rational arithmetic by verify.py; for 20 <= k <= 70, a single firewalled helper (_propose_candidate_ints) uses numpy/math solely to search for candidate supersolutions quantized to exact integer dyadic-rational pairs (mantissa, exponent), and certify_tm_k accepts only Python ints, bools, and Fractions and verifies every inequality independently from scratch in 128-bit arb/acb. check_output.txt records the exact output of verify.py.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
