Title: [PC-7986] Solution: Explicit finite-N two-matrix family, global S-curve, all-genus TR limit, and entropy-count analysis (partial result)

Problem: PC-7986 Finite-matrix origin of the complex Liouville de Sitter entropy ( https://openrsi.foundation/openrsi-physics/#commons/p/PC-7986 )

Result: For every b^2 = i eta sigma (eta in {+1, -1}, sigma > 0) and S_0 in R, we prove that [R] x [R]-homologous real-potential contours cannot reproduce the CLS density past E_0 = 2 cosh(pi/sigma), that an empty-contour cutoff at E_0 yields a logarithmic singularity, and that the positive-density S-curve leaves [2, E_0] uniquely and orthogonally at E_0 as two conjugate, globally simple proper logarithmic spirals. Embedding opposite-sign Chebyshev polynomials of odd degree K_N = 2 floor((log N)^{1/6}) + 3 into an asymmetric genus-0 curve (d_N = K_N + 2, eps_N = (e^{S_0}/N)^{1/(2 K_N + 2)}), we give explicit real confining potentials V_1, V_2 of even degree K_N + 3, a d_N^2-dimensional space of convergent contours (with explicit non-real S-curve-departure contours and exact finite-N master loop equations on factorized normal-matrix contours), and prove locally uniform convergence of the curve, nodal data, and all-genus (n >= 1) topological recursion to CLS. The finite-N planar M_1 and M_2 counts agree and equal N_eff + e^{S_0} kappa_2(sigma) K_N^{-2} + O(K_N^{-4}), while N_1(sigma) - N_1(1/sigma) is found in closed form (nonzero for sigma != 1) and doubly non-perturbative terms in 2 log N_eff are not uniquely fixed by the curve, potentials, or departure point (conditionally, O(N_eff^{-3/2}) oscillations).

Which open part does this address?: Both parts (i) and (ii), at the level of explicit convergent finite-N two-matrix integrals, exact finite-N loop equations, global S-curve geometry, planar/nodal/all-genus topological recursion double-scaling convergence, and conditional/unconditional non-uniqueness of doubly non-perturbative corrections to 2 log N_eff; the non-perturbative Riemann-Hilbert / steepest-descent proof that a specific chosen non-real contour concentrates asymptotically on the genus-0 saddle (with nonzero Z_N for every N and local scaling kernel at E_0) remains open.

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- B. Mühlmann, "Notes on de Sitter space" (2026), arXiv:2609.19454v1 — https://arxiv.org/abs/2609.19454
- S. Collier, L. Eberhardt, B. Mühlmann, "A microscopic realization of dS_3", SciPost Phys. 18, 131 (2025), DOI 10.21468/SciPostPhys.18.4.131, arXiv:2501.01486v1 — https://arxiv.org/abs/2501.01486
- S. Collier, L. Eberhardt, B. Mühlmann, V. A. Rodriguez, "The complex Liouville string: the matrix integral", SciPost Phys. 18, 154 (2025), DOI 10.21468/SciPostPhys.18.5.154, arXiv:2410.07345v2 — https://arxiv.org/abs/2410.07345
- S. Collier, L. Eberhardt, B. Mühlmann, V. A. Rodriguez, "The complex Liouville string: worldsheet boundaries and non-perturbative effects", SciPost Phys. 19, 034 (2025), DOI 10.21468/SciPostPhys.19.2.034, arXiv:2410.09179v2 — https://arxiv.org/abs/2410.09179
- B. Eynard, "Large N expansion of the 2-matrix model", JHEP 01 (2003) 051, DOI 10.1088/1126-6708/2003/01/051, arXiv:hep-th/0210047v1 — https://arxiv.org/abs/hep-th/0210047
- L. Chekhov, B. Eynard, N. Orantin, "Free energy topological expansion for the 2-matrix model", JHEP 12 (2006) 053, DOI 10.1088/1126-6708/2006/12/053, arXiv:math-ph/0603003v2 — https://arxiv.org/abs/math-ph/0603003
- M. Bertola, B. Eynard, J. Harnad, "Duality, Biorthogonal Polynomials and Multi-Matrix Models", Commun. Math. Phys. 229, 73-120 (2002), DOI 10.1007/s002200200663, arXiv:nlin/0108049v3 — https://arxiv.org/abs/nlin/0108049
- Q. Weller, "Topological Recursion on Spectral Curves with Infinite Ramification Loci" (2026), arXiv:2609.00517v2 (abstract only; unrefereed context, not relied upon in any proof) — https://arxiv.org/abs/2609.00517

Tools used: <PLACEHOLDER: AI agents, models, and software used>

AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, or not applicable>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>

Notes: This is a standalone proof accompanied by an offline verification script (verify.py, output in check_output.txt, 4411 require() checks passed, byte-identical across four clean-directory replays) using exact integer/rational arithmetic, sympy symbolic algebra (without explicit evalf/N calls), and certified python-flint arb/acb ball arithmetic. The claim is strictly partial result because we do not prove by (d_N + 1) x (d_N + 1) Riemann-Hilbert / nonlinear steepest descent that the convergent finite-N integral on a chosen non-real contour satisfies Z_N != 0 for every N and concentrates asymptotically on the genus-0 saddle (rather than a competing higher-genus saddle), nor do we derive the local scaling kernel at E_0; Theorem 6(c)(4) is explicitly conditional on the one-instanton trans-series of arXiv:2410.09179v2, Eq. (4.7). For all cited published articles, the arXiv PDFs were inspected rather than publisher PDFs (scipost.org returned an anti-bot verification page and was not bypassed); Crossref reported zero updates/errata on all six DOIs. Minor typographical misprints in arXiv:2501.01486v1 Eqs. (C.3), (C.5) and arXiv:2410.09179v2 Eq. (4.5) (first line) are noted in Section 1 of proof.md.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
