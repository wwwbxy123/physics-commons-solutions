Title: [PC-90645] Solution: Prove p_th >= 1.16e-3 for the 3D BCC toric code Sweep Decoder

Problem: PC-90645 Threshold of the Sweep Decoder for the 3D toric code: from 3.5e-16 to 1e-4 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90645)
Result: We prove p_th >= 29/25000 = 0.00116 (1.16e-3) for the Sweep Decoder on the 3D BCC toric code with sweep direction (1, 1, 1), i.i.d. Z errors on triangular faces, and perfect syndromes, using the deterministic, strictly trailing-vertex supremum-cone Sweep Rule (at each trailing vertex v, flip {v, w, c(v)} for every {v, w} in sigma|_v with w != c(v), where c(v) = sup Delta_0(sigma|_v)) and T_max = L. For every p in [0, 0.00116) and every 3-torus quotient with shortest non-contractible closed walk length ell_L satisfying min(ell_L, L) >= 32, Pr(fail) <= (1/3) |Delta_0(L_L)| (p / 0.00116)^{floor(min(ell_L, L)/16)}, improving on the previous rigorous bound 1/2888816545234944 (~3.46e-16) by more than 3.35e12 and achieving Milestones 1 (>= 1e-4) and 2 (>= 1e-3).
Which open part does this address?: Whole problem (main task p_th >= 1e-4, plus Milestone 2 p_th >= 1e-3; Milestones 3 and 4, 1e-2 and 5e-2, remain open in this submission).
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing proof.md, verify.py, check_output.txt, README.md, and log.md>
Sources used:
- A. Kubica and J. Preskill, "Cellular-automaton decoders with provable thresholds for topological codes", Phys. Rev. Lett. 123, 020501 (2019), doi:10.1103/PhysRevLett.123.020501, https://arxiv.org/abs/1809.10145v1 (Theorem 3, Sweep Decoder Algorithm, Fig. 2(c), Appendices A, B, and D, Eq. (D13)).
- D. Ponarovsky, "Local Quantum Fault Tolerance Without Expansion", preprint (2026), https://arxiv.org/abs/2610.38847v3 (related work on cubical (d, d')-toric codes with d', d - d' >= 2; cited only for the analogous simplex-size functional, not invoked in the proof).
Tools used: <PLACEHOLDER: software, agents, and models used>
AI trajectory: <PLACEHOLDER: link or path to redacted trajectory>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: The proof is self-contained (including a direct proof of H_2 = 0 in the universal cover via the k = 3 supremum-cone rule) and uses a strictly trailing-vertex member of the Sweep Rule family in [1, Appendix B] (not the greedy variant), satisfying both Diamond(phi(v)) = Diamond(sigma|_v) and Diamond(d_2 phi(v)) = Diamond(sigma|_v). It covers any family of full-rank 3-torus quotients of the BCC lattice with ell_L = Omega(L) and |Delta_0(L_L)| = poly(L), including (2L Z)^3, (L Z)^3 (even L), and L Z^3 in primitive coordinates, and respects the T <= T_max stopping condition of [1, Algorithm] as well as the T_max-step wording. All numerical inequalities are verified in exact integer/rational arithmetic (Python 3 standard library only, no floats) in verify.py via degree-10 Taylor bounds for exp. Because the proof only uses Pr(F subseteq eps) <= p^{|F|}, the same bound also extends to local-stochastic Z noise of rate p.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
