Title: [PC-90635] Solution: Rigorous circuit-level union-find threshold p_th > 1.904e-5 (with exponential suppression)

Problem: PC-90635 A usable threshold for the union-find decoder: from 6.6e-26 to 1e-8 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90635)
Result: We prove p_th >= p_0 = (256/3125)^(3/4) * 2957^2957 / 2958^2958 > 1.904e-5 (in (1.90468e-5, 1.90469e-5)) for the simultaneous half-edge unweighted union-find decoder on the odd-d [[d^2, 1, d]] rotated surface code under circuit-level local stochastic Pauli noise (no independence assumed), improving on 6.6e-26 and clearing Milestones 1 (1e-8) and 2 (1e-6). Moreover, p_L(d, p) <= 25600 (2d+3)(d+1)(d+3) (1 - p/p_0)^(-1) (p/p_0)^(ceil(d/3)) for all odd d >= 3 and p in [0, p_0). Under the alternative single-qubit-wire location convention (two locations per CNOT), the same proof gives p_th > 1.397e-5.
Which open part does this address?: Whole problem (task p_th >= 1e-8; achieves Milestones 1 and 2; Milestones 3 and 4, 1e-4 and 1e-3, remain open in this submission).
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem (standalone exact-arithmetic verifier verify.py passed; see check_output.txt)
Materials: <PLACEHOLDER: link to public repository or gist>
Sources used:
  - S. Yoshida, E. Lake, and H. Yamasaki, "Proof of a finite threshold for the union-find decoder", arXiv:2602.20238v2 (2026), https://arxiv.org/abs/2602.20238
  - N. Delfosse and N. H. Nickerson, "Almost-linear time decoding algorithm for topological codes", Quantum 5, 595 (2021), https://arxiv.org/abs/1709.06218 (DOI: 10.22331/q-2021-12-02-595)
Tools used: <PLACEHOLDER: tools and models used>
AI trajectory: <PLACEHOLDER: link or path to redacted trajectory>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | role>
Notes: The proof uses the 6-step CSS syndrome-extraction circuit of arXiv:2602.20238v2, SI S1, Eqs. (S6)-(S9), written out in full in proof.md Section 2 with three minor typographical points in SI S1 noted: (i) 0-indexed coordinates {0, ..., d-1}^2 matching Eq. (S2) and Fig. 1; (ii) the Z-CNOT target subscript in Eqs. (S6)-(S9) is f_Z rather than f_X; (iii) Fig. S1 draws a different Z-CNOT ordering that does not commute with the X-stabilizer CNOTs, whereas Eqs. (S6)-(S9) commute and give distance d. We also note that the hook edge (0, 2, -1) has Euclidean length sqrt(5) rather than sqrt(3), and we do not rely on Lemma S1 or Remark 10's xi <= 10; instead we include all idle steps plus optional noisy initial data-qubit resets and noisy final data-qubit Z measurements (with the final inferred Z-detector layer r = d) and count circuit locations directly. The proof is self-contained and handles arbitrary boundary-vertex identification conventions (distinct leaves, two boundary vertices, or a single shared boundary vertex).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
