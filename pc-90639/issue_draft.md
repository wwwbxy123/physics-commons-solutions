Title: [PC-90639] Solution: Nematic phase of hard rods on Z^2 for every length k >= 84 (Milestones 1 and 2)

Problem: PC-90639 Nematic order of hard rods on the square lattice: from length 10^72 to 1000, and down to 7 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90639)
Result: We prove that for every integer k >= 84, at the explicit fugacity z = (1 - exp(-2/k)) * exp(2) > 0, the model of k x 1 and 1 x k hard rods on Z^2 admits an infinite-volume DLR Gibbs measure that is invariant under all lattice translations of Z^2, has truncated two-point correlations decaying exponentially with distance (rate c_k = 1/(2400 k) for all bounded local observables), and has horizontal and vertical rod densities satisfying rho_H > 0.48/k > 0.02/k > rho_V. This improves the previous rigorous bound k >= 10^72 (He, arXiv:2607.10510v1) and covers every k >= 100 and every k >= 1000.
Which open part does this address?: Milestones 1 (every k >= 1000, the main task) and 2 (every k >= 100), proved for all k >= 84. Milestones 3 (k >= 20) and 4 (k = 7) remain open in this submission.
Earlier submissions this builds on: None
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
Notes: The proof is self-contained (including the planar thickening lemma and the complex-weight Kotecky-Preiss cluster expansion via Penrose's partition) and avoids the 1D Mayer cluster expansion by working at zk ~ 14.78 with the exact 1D renewal representation Z_s(n) = C exp(p n)(1 + delta_n), 1D row-bridge polymers, and a morphologically opened (H, V, E) d x d pixel-crossing Peierls bound (d = floor(k/12), m = 11, block side L = 720 d) whose pinwheel E-rectangles and oriented dual loops reduce to a 2 x 2 transfer matrix and E-cluster tree bound. All numerical inequalities are elementary (no grid search or numerical root-finding) and certified in 128-bit ball arithmetic (python-flint arb) and exact rational arithmetic by verify.py; check_output.txt records its output.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
