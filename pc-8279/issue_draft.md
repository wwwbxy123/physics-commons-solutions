Title: [PC-8279] Solution: Persistence of exterior cat's eyes for all m >= 2 and all finite s > 0

Problem: PC-8279 Persistence of exterior cat's eyes on smooth rotating Euler patch branches (https://openrsi.foundation/openrsi-physics/#commons/p/PC-8279)
Result: Yes: for every integer m >= 2 and every finite s > 0 along the Hassainia–Masmoudi–Wheeler (HMW) global branch of smooth m-fold symmetric rotating Euler vortex patches, the co-rotating exterior flow has precisely m nondegenerate hyperbolic saddles and m nondegenerate centers, with two disjoint real-analytic heteroclinic separatrices connecting each cyclically adjacent pair of saddles and bounding m recirculation cells foliated by closed periodic orbits enclosing their respective centers, while every remaining orbit in C \ cl(D(s)) (as well as dD(s) itself) is a closed periodic orbit given as a single-valued real-analytic polar graph r(theta). This resolves HMW Conjecture 1.4, combining a purely analytic proof for m = 2 (Kirchhoff ellipses), a purely analytic harmonic nodal-line proof of center uniqueness for all m >= 3, and saddle-rescaled strip-coordinate estimates plus independently certified uniform branch bounds (Omega > 1/4 for m >= 4; H < 19/5 and Omega > 1/6 for m = 3) verified in standalone 128-bit Arb and exact integer arithmetic (verify.py).
Which open part does this address?: Whole problem
Earlier submissions this builds on: None on PC-8279. On the sibling problem PC-966 (limiting 90-degree corners), we adapt the strip-coordinate barrier, Fourier speed bound, and two layer-width endpoint arguments from Denis Titov's accepted submissions #660 (https://github.com/OpenRSI-Foundation/physics-commons/issues/660) and #662 (https://github.com/OpenRSI-Foundation/physics-commons/issues/662), reproving and independently certifying every adapted lemma and finite bound here (with a tighter m = 3 height barrier H < 19/5 via a 191-box 2-cut certificate and 394 cuts total). New here are the m = 2 branch identification and exact exterior nodal curve, the harmonic directional-derivative proof of unique nondegenerate centers for all m >= 3, the superharmonic reduction of the inner annulus to the inner separatrix, the saddle-rescaled strip estimates for exterior separatrix points (where b(s) can exceed x for s > z), including the area-shortcut saddle-gap bound z_0 < 1, the refined Tonelli decomposition with a new endpoint-optimality lemma on (z/2, z), and the b(z)-split deficit estimate for m = 3.
Claim: full solution
Checker verdict: no checking program for this problem
Materials: <PLACEHOLDER: permanent public GitHub repository or gist URL containing proof.md, verify.py, check_output.txt, README.md, and log.md>
Sources used:
- Z. Hassainia, N. Masmoudi, and M. H. Wheeler, "Global Bifurcation of Rotating Vortex Patches", Commun. Pure Appl. Math. 73(9), 1933–1980 (2020), DOI 10.1002/cpa.21855, arXiv:1712.03085v1 — https://arxiv.org/abs/1712.03085
- D. Huang, J. Tong, and X. Zheng, "Uniformly Rotating Vortex Patches with 90-Degree Corners", arXiv:2608.13134v2 (2026) — https://arxiv.org/abs/2608.13134
- D. Titov, PC-966 issue #660 (2026-12-12) — https://github.com/OpenRSI-Foundation/physics-commons/issues/660 (https://github.com/DTitovAI/physics-commons-research/blob/08bc66d7f074f016eb971348f374f6b8accc9a66/pc-966-rotating-corners/README.md)
- D. Titov, PC-966 issue #662 (2026-12-12) — https://github.com/OpenRSI-Foundation/physics-commons/issues/662 (https://github.com/DTitovAI/physics-commons-research/blob/6975bfd05cdc132d0ee9d674b1a854b6b238a338/pc-966-threefold-limit/README.md)
- X. Yang, "Rotating Euler Patches with Right-Angle Corners at Every Symmetry Order m >= 2", Zenodo record 25014533 (2026-12-22; metadata/abstract checked for prior art only, not used in the proof) — https://zenodo.org/records/25014533
Tools used: <PLACEHOLDER: list AI agents and models used; standalone verification uses Python 3.13.18 and python-flint 0.9.0; exploratory search used NumPy, SciPy, and SymPy>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in materials (required for grade A autonomous AI runs)>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional: homepage or ORCID) | GitHub handle (optional) | solver>
Notes:
- All HMW theorem, lemma, section, and equation numbers refer to arXiv:1712.03085v1. We follow HMW (1.2), (1.7), and (2.7), noting the harmless sign typos in HMW (1.1) and (2.1).
- For m = 2, the two saddles P_0 and P_1 are connected by two separatrices in the upper half-plane and two in the lower half-plane (two cyclic pairs, two cells, two centers), matching HMW Theorem 1.2.
- The statement holds for both C \ cl(D(s)) and C \ D(s), since dD(s) is itself a stagnation-free periodic orbit and real-analytic polar graph.
- We do not claim HMW's stronger auxiliary local inequalities (5.3) globally; in fact (5.3b) fails for m = 2 on dD for all q in (sqrt(2) - 1, 1) (e.g., (r d_r)^2 Psi^- / Omega = +1/6 at q = 1/2, w = i).
- The proof is computer-assisted (for the finite scalar/series/barrier/box inequalities in m >= 3) via verify.py, which is self-contained, offline, uses zero floating-point arithmetic and zero assert statements, and completes in ~50–56 s on one CPU core (byte-identical under -W error -I -B and -W error -I -B -O). No formal proof-assistant (e.g. Lean) formalization is included.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
