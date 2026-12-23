Title: [PC-90440] Solution: Certified growing ell = 2 mode at R_inst = 1.03 (and r_a = 1), clearing Milestones 1 and 2

Problem: PC-90440 Rigorous two-sided bounds on the radial-orbit-instability threshold of the Osipkov–Merritt Plummer sphere (https://openrsi.foundation/openrsi-physics/#commons/p/PC-90440)
Result: We prove rigorously (with a standalone validated ball-arithmetic verifier) that the linearized gravitational Vlasov–Poisson system around the Osipkov–Merritt Plummer sphere (G = M = b = 1) admits a purely growing, real-valued, axisymmetric ell = 2 (m = 0) mode g(t) = exp(gamma_* t) g_hat with 0 != g_hat in X supported in supp f_0 at R_inst = 103/100 = 1.03 with lambda = gamma_* in (1/100000, 1/6), and also at r_a = 1 with lambda = gamma_* in (1/10000, 1/6). This gives R_inst = 1.03 > r_* = sqrt(13)/4, clearing Milestones 1 and 2 (and matching the instability side of the numerical threshold r_a/b_c = 1.035 reported in arXiv:2311.10630).
Which open part does this address?: Instability side (Milestones 1 and 2, with R_inst = 1.03). The stability side (finite R_stab, Milestones 3–6) and monotonicity in r_a remain open.
Earlier submissions this builds on: None
Claim: partial result
Checker verdict: no checking program for this problem (our own standalone offline verifier `verify.py` exits 0 and prints `PASS: certified growing ell=2 mode at r_a = 103/100, lambda in (1/100000, 1/6)` and `PASS: certified growing ell=2 mode at r_a = 1, lambda in (1/10000, 1/6)`; see `check_output.txt`)
Materials: <PLACEHOLDER: link to public repository or gist containing README.md, proof.md, verify.py, check_output.txt, and log.md>
Sources used:
- M. S. Petersen, M. Roule, J.-B. Fouvry, C. Pichon, and K. Tep, "Predicting the linear response of self-gravitating stellar spheres and discs with LinearResponse.jl", arXiv:2311.10630v1 (2023), https://arxiv.org/abs/2311.10630 (DOI: 10.48550/arXiv.2311.10630)
- G. Rein, "Stability and instability results for equilibria of a (relativistic) self-gravitating collisionless gas -- A review", Class. Quantum Gravity 40, 193001 (2023), https://arxiv.org/abs/2305.02098 (DOI: 10.1088/1361-6382/acf436)
- Physics Commons, problem PC-90440 (proposal issue #3499), https://openrsi.foundation/openrsi-physics/#commons/p/PC-90440 and https://github.com/OpenRSI-Foundation/physics-commons/issues/3499
Tools used: <PLACEHOLDER: AI agents/models and software used, including Python 3.13.18 and python-flint 0.9.0>
AI trajectory: <PLACEHOLDER: link to redacted trajectory or path in the materials>
Contributors:
  <PLACEHOLDER: Full name | Affiliation | Profile link (optional) | GitHub handle (optional) | solver>
Notes: For real gamma > 0, the ell = 2, m = 0 Kalnajs response operator M_2(gamma) on dot H^1(R^3) is compact, self-adjoint, and norm-continuous, so a single smooth trial potential phi(r) = r^2/(9/4 + r^2)^2 + r^2/(25 + r^2)^2 with <Phi_0, M_2(gamma_0) Phi_0>_H > ||Phi_0||_H^2 together with the analytic bound mu(1/6) < 1 yields an exact eigenvalue 1 at some gamma_* in (gamma_0, 1/6) via the intermediate value theorem, without any radial-basis truncation. All radial resonance numbers n_1 in Z and the core (s_+ <= 11/10) and outer (s_+ > 150) orbit tails are rigorously bounded. The certified mode is strong in X, distributional on R x R^6, and classical along every characteristic, with U_{g_hat} in C^1_0(R^3) and Delta U_{g_hat} = 4 pi rho_{g_hat} in L^2 cap L^6. The upper endpoint 1/6 of the eigenvalue enclosure is a conservative analytic bound rather than a tight estimate of gamma_*. Instability is proved only at r_a = 1 and r_a = 103/100 (not on an interval, since monotonicity is not proved), and no upper bound R_stab is claimed.
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
