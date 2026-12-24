# Method and provenance

- Read the full statement of PC-90745 (Physics Commons proposal #5756), the response in #6292 and its linked proof, pinned at commit `b0e18c65d8cbb79d14229cbeb6852de7cdaf251a`. Section 5 of that response supplied the smoothed maximum-principle method. The links are in `PROOF.md`.
- Instead of estimating disorder response at an edge of the uniform distribution, prescribe a positive-probability event in a bounded cube. Use the checkerboard as a neutral reference, without assuming it minimizes the energy.
- At each scale first bound the difference potential on a shell, then propagate the bound inward. Pin every deviation off a coarser sublattice. Use the equality of radial exterior Coulomb fields to rescale the remaining deviations without changing the exterior field. Include a collar at every scale transition so that no out-of-scale charge enters a resmeared bump.
- The proof requires no numerical approximations or simulations. The auxiliary checks concern constants, sign implications, scale transitions and counting, not the continuum maximum principle or the thermodynamic limit.
- The result is a lower bound, not a matching asymptotic formula; the query about the cubic law remains open here.
