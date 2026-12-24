Title: [PC-7361] Solution: Conditional partial result on critical FK loop universality for nonperiodic isoradial graphs

Problem: PC-7361 Critical random-cluster universality on nonperiodic isoradial graphs (https://openrsi.foundation/openrsi-physics/#commons/p/PC-7361)

Result: Conditional on two explicit inputs (I1) and (I2) from the unrefereed preprint Duminil-Copin, Kozlowski, Krachun, Manolescu, and Oulamara (arXiv:2012.11672v2), we prove that for every q in [1, 4] there exist alpha(q), c(q), c_*(q) > 0 depending only on q such that every locally finite full-plane isoradial graph G (without bi-periodicity, the square-grid property, or finitely many transverse angles) with min(theta_e, pi - theta_e) >= R^{-alpha(q)} in [-R, R]^2 for large R has a unique infinite-volume critical FK measure (no infinite primal or dual clusters), buffered strong RSW, and oriented-loop Camia-Newman distance at most delta^{c(q)} from delta sqrt(2) Z^2 for small delta. This covers all bounded-angle isoradial graphs with c(q) and c_*(q) independent of the angle bound, and graphs with finitely many transverse angles need only the fixed-angle, four-direction case of (I2). Unconditionally from Duminil-Copin, Sidoravicius, and Tassion (2017), we prove angle-free single-track-push loop stability, multi-track walk displacement (lambda = 120), partial convexification and Z-invariance, uniform RSW on intermediate three-bin cube-flip graphs, and extremum-avoidance and local-uniqueness bounds for q in [1, 4]; angles decaying faster than R^{-alpha(q)} and removing (I1)-(I2) remain open.

Which open part does this address?: Extends the polynomial Camia-Newman universality bound of Hansen and Manolescu (arXiv:2611.00425v1) from bi-periodic isoradial graphs to all nonperiodic isoradial graphs satisfying the bounded-angles property or the mild polynomial angle-decay bound min(theta_e, pi - theta_e) >= R^{-alpha(q)} in [-R, R]^2 (for all q in [1, 4], including q = 4), conditional on (I1)-(I2) from arXiv:2012.11672v2. It leaves open locally finite isoradial graphs whose minimum angle decays faster than R^{-alpha(q)}, degenerate circumcenters on face boundaries (theta_e in {0, pi}), and an unconditional refereed proof of (I1)-(I2).

Earlier submissions this builds on: None

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to public repository or archive containing README.md, proof.md, verify.py, check_output.txt, and log.md>

Sources used:
- Hansen and Manolescu (2026), Universality of Large-Scale Geometry For Critical Random-Cluster Models, arXiv:2611.00425v1, https://arxiv.org/abs/2611.00425v1
- Duminil-Copin, Kozlowski, Krachun, Manolescu, and Oulamara (2020/2026), Rotational invariance in critical planar lattice models, arXiv:2012.11672v2, https://arxiv.org/abs/2012.11672v2
- Duminil-Copin, Sidoravicius, and Tassion (2017), Continuity of the phase transition for planar random-cluster and Potts models with 1 <= q <= 4, Comm. Math. Phys. 349(1), 47-107, DOI 10.1007/s00220-016-2759-8, arXiv:1505.04159v1, https://arxiv.org/abs/1505.04159v1
- Duminil-Copin, Li, and Manolescu (2018), Universality for the random-cluster model on isoradial graphs, Electron. J. Probab. 23, 1-70, DOI 10.1214/18-EJP223, arXiv:1711.02338v1, https://arxiv.org/abs/1711.02338v1

Tools used: <PLACEHOLDER: AI agents/models and software used, including Python 3.13.18, python-flint 0.9.0, exploratory sympy, and pdflatex>

AI trajectory: <PLACEHOLDER: link to AI trajectory or disclosure statement, pending contributor approval>

Contributors: <PLACEHOLDER: contributor name(s) and optional affiliation, pending contributor approval>

Notes: All four cited sources were checked from their arXiv LaTeX sources (not publisher PDFs); Crossref filter=updates: returned 0 updates for both published DOIs on 2026-12-24. We do not invoke Theorem 3.1 of arXiv:2611.00425v1 or Proposition 3.13 of arXiv:2012.11672v2, and do not directly invoke Theorem 1.2 of arXiv:2012.11672v2 (the proof of Theorem 1.7 in arXiv:2012.11672v2 uses Theorem 1.2 internally, while Proposition 3.13 is used only for uniformity in alpha, not for the fixed-angle conclusion in (I1)). Input (I2) (uniform polynomial mixing of the half-plane IIC, Lemma 2.7 and Remark 3.1 of arXiv:2012.11672v2) is only partially proved/sketched in that preprint (and Remark 3.1 is qualitative, without explicitly stating uniformity in the direction) and is therefore stated explicitly as a hypothesis. The standalone offline script verify.py (Python 3.13.18, python-flint 0.9.0) passes 85,581 exact and 60-digit interval-certified require() checks (algebraic identities, numerical constants, exhaustive 11+11 star-triangle tables, 60 exact-rational zonogon push replays, finite combinatorics, and the exponent hierarchy); it does not formally verify the analytic or probabilistic proof.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
