Title: [PC-1595] Solution: Counterexample with infinite first elementary symplectic capacity

Problem: PC-1595 Finiteness of Hutchings' first elementary symplectic capacity for four-dimensional Liouville domains — https://openrsi.foundation/openrsi-physics/#commons/p/PC-1595
Result: No: Hutchings' first elementary symplectic capacity c_1 (also denoted c_1^Alt) is not finite for every compact four-dimensional Liouville domain. Let X be an explicit smoothed product of two once-punctured tori inside (T^4 \ D, omega_0), where D = (E x {0}) U ({0} x E) and E = R^2/Z^2; we prove that there exists a compact connected nondegenerate collar-graph perturbation (X_f, lambda_f) inside int(X) with connected boundary such that c_hat_k(X_f, d lambda_f) = c_k(X_f, lambda_f) = c_k^tame(X_f, d lambda_f) = +infinity for all k >= 1, and likewise for (X, lambda) itself (both under the supremum definition and along any nondegenerate collar-graph approximation with f_n -> 0 in C^0) and for the standard integral four-torus (T^4, omega_0). More generally, the same holds for any closed symplectic 4-manifold or nondegenerate compact 4D Liouville domain whose interior admits a symplectic embedding of (T^4 \ D, c omega_0) for some c > 0.
Which open part does this address?: Whole problem (answers the yes/no finiteness question in the negative with an explicit counterexample; also gives c_k = +infinity for all k >= 1 and for the standard integral four-torus, while not classifying which other Liouville domains have finite c_1).
Earlier submissions this builds on: None
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>
Sources used:
- Michael Hutchings, An elementary alternative to ECH capacities, PNAS 119 (2022), no. 35, e2203090119, DOI 10.1073/pnas.2203090119, arXiv:2201.03143v3 — https://arxiv.org/abs/2201.03143v3
- Peter Albers, Barney Bramham, Chris Wendl, On nonseparating contact hypersurfaces in symplectic 4-manifolds, Algebr. Geom. Topol. 10 (2010), no. 2, 697-737, DOI 10.2140/agt.2010.10.697, arXiv:0901.0854v3 — https://arxiv.org/abs/0901.0854v3
- Kei Irie, Strong closing lemmas in Hamiltonian dynamics, arXiv:2512.05523v1 (context only) — https://arxiv.org/abs/2512.05523
- Michael Hutchings, Elementary spectral invariants and three-dimensional Reeb dynamics, arXiv:2605.12958v1 (context only) — https://arxiv.org/abs/2605.12958
- Gabriel Beiner, Infinite ECH Capacities and Anosov Flows, arXiv:2606.28316v2 (context only) — https://arxiv.org/abs/2606.28316v2
- Gabriel Beiner, The ECH and alternative ECH capacities of closed symplectic 4-manifolds, arXiv:2608.19042v2 (context and definition of c_k^tame only) — https://arxiv.org/abs/2608.19042v2
Tools used: <PLACEHOLDER: AI agents/models and software used, e.g., Python 3.13 and SymPy 1.14.0>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in the materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | ORCID or homepage (optional) | GitHub handle (optional) | role>
Notes: The proof is elementary and self-contained (no Seiberg-Witten theory, ECH, SFT, Gromov-Taubes or Bishop compactness, or geometric measure theory). The sole external theorem used in Theorem 1 is C^infinity-generic nondegeneracy of contact forms (Albers-Bramham-Wendl, Appendix A, Theorem 13 in arXiv:0901.0854v3); no unrefereed preprint theorem is used. For arXiv:2201.03143v3 and arXiv:0901.0854v3, only the arXiv v3 LaTeX sources were inspected (not publisher PDFs), and Crossref returned 0 updates for both DOIs on 2026-12-24. The companion script verify.py checks the algebraic, matrix, differential-form, geometric, and rational inequality steps (exact Python int/Fraction and SymPy, no user-level floating point); it is not a formal proof-assistant verification of the full analytic proof. Note that the proof picks (J, x) depending on the energy bound L, and does not resolve Beiner's Questions 4.15 (all disconnected-boundary Liouville domains) or 4.16 (D* Sigma_g for g >= 2).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
