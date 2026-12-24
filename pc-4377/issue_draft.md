# Issue Title

[PC-4377] Solution: Large-N dispersive bootstrap for the total QCD stress-energy tensor with glueball mixing

# Issue Body

Problem: PC-4377 Large-N hadronic dispersive bootstrap for the QCD stress-energy tensor incorporating glueball mixing (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4377)

Result: We formulate a self-contained large-N dispersive bootstrap for confining 4D SU(N) QCD with fixed Nf >= 2 massless flavors probed by the conserved total energy-momentum tensor, combining exact spin-0 and spin-2 projections, Ward identities, rotated linear finite-N unitarity matrices, and a two-sector pinched-weight (double-zero) congruence that resolves leading-order decoupling, NLO sign-indefinite poles and negative double-trace cuts, O(N^(-1/2)) near-degenerate glueball-meson mixing, and quark-gluon RG asymmetry. We specify the exact six-observable core system (plus optional 3x3 glueball-pair, elastic pion-glueball, and quark-tensor channels), infrared arc, and ultraviolet subtractions, proving the reachability condition 2k >= p + q (including a dyadic (K+2)-shell witness showing the glueball tensor-radius moment b_{2,1}^{(G)} is unbounded at infinite cutoff without finite-energy sum rules or a sub-quadratic Pomeron intercept, while b_{0,1}^{(G)} is bounded). We certify exact-rational planar spin-2 bounds up to n_max = 6 reaching 35571/200000 = 0.177855 (within 0.016% of the su-pole witness 0.177827...) and a full-crossing bound 48581/50000 = 0.97162, plus a feasibility witness and six negative controls in verify.py.

Which open part does this address?: Whole problem

Earlier submissions this builds on: None

Claim: full solution

Checker verdict: no checking program for this problem (standalone exact-arithmetic verifier `verify.py`, Python 3 standard library only, reports 15/15 checks PASSED in `check_output.txt`)

Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, log.md>

Sources used:
- https://arxiv.org/abs/2606.19420 (unrefereed 2026 preprint, context only)
- https://arxiv.org/abs/2610.31578 (unrefereed 2026 preprint, context only)
- https://arxiv.org/abs/2611.16824 (unrefereed 2026 preprint, context only)
- https://arxiv.org/abs/2203.11950 (JHEP 08 (2022) 151)
- https://arxiv.org/abs/1912.08940 (JHEP 07 (2020) 035)
- https://arxiv.org/abs/2012.08538 (JHEP 02 (2022) 186)
- https://arxiv.org/abs/1810.05116 (JHEP 12 (2018) 008)
- https://arxiv.org/abs/1209.1516 (JHEP 12 (2012) 119)
- https://arxiv.org/abs/2101.02395 (Phys. Lett. B 823 (2021) 136751)
- https://arxiv.org/abs/2203.13493 (JHEP 10 (2022) 046)
- https://arxiv.org/abs/hep-ph/9908261 (Nucl. Phys. A 671 (2000) 332; erratum Nucl. Phys. A 692 (2001) 647)
- https://arxiv.org/abs/1806.10591 (Phys. Rev. D 98 (2018) 034009)
- https://arxiv.org/abs/2405.07815 (Phys. Lett. B 859 (2024) 139138)
- https://arxiv.org/abs/2011.02957 (JHEP 05 (2021) 280)
- https://arxiv.org/abs/hep-ph/9802419 (Les Houches Lectures, 1997)

Tools used: <PLACEHOLDER: list AI agents and models used>; exploratory computations used Python 3 with numpy, scipy (HiGHS), sympy, mpmath, python-flint, cvxpy, clarabel, highspy, and scs, plus pdftotext, pdfinfo, pdflatex, curl, and gh; final verify.py uses only the Python 3 standard library

AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials, if applicable>

Contributors:
  <PLACEHOLDER: Full name | Affiliation | Optional profile link | Optional GitHub handle | solver>

Notes: All proofs and derivations in proof.md are self-contained and do not rely on the three unrefereed 2026 preprints (which are cited solely for motivation and locator comparison; note arXiv:2611.16824v1 has no Section 3.3 and Eq. (3.33) sits in Section 3). Standard physical inputs of the large-N confining QCD bootstrap setting (confinement, chiral symmetry breaking, Regge bounds, leading-twist pQCD scaling, and pole isolation for the infinite-cutoff decomposition) are itemized explicitly in Table 0 of proof.md, and the fixed-Nf limit is kept strictly separate from a brief comparison to the Veneziano limit. All 15 checks in verify.py use pure Python standard-library exact rational and rational-interval arithmetic with zero floating-point operations and reproduce identically offline via `env -i python3 -W error -I -B verify.py`.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
