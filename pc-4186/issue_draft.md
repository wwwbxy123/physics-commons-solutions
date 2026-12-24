# [PC-4186] Solution: Large-N_c one-flavor eta' scattering sits strictly inside the 4D scalar bootstrap island and does not realize edge BD

Problem: PC-4186 (https://openrsi.foundation/openrsi-physics/#commons/p/PC-4186)

Result: We prove unconditionally (in exact rational and 60-digit interval arithmetic) all-spin dispersive bounds -99/40 <= g_3 := c_{0,1}/c_{1,0} <= 9/8, universal gap bounds g_3 >= -12/(L^2 - 4/3) for all L^2 > 4 (sharpened via cubic-Sturm certificates to g_3 >= -249/304 at L = 3.4), and three closed-form nonperturbatively unitary primal families certifying O(1) separation of A = (0,0,0) from BC (c_{1,0}^max(0) > 0.0104) and BD (c_{0,1}^max(0) > 0.00125) plus strict interiority in I_2 and I_3 on projective-cone and super-quadratic weak-coupling regimes. Conditionally on standard large-N_c N_f = 1 confining QCD hypotheses (Kaiser-Leutwyler delta-expansion, Witten-Veneziano anomaly scaling, stability window 0 <= 2 m_{eta'} < M_{0++}, planar resonance/inelasticity scaling), across all three quark-mass regimes (m_q = 0, M_0^2 = O(1/N_c), and finite m_q = O(1) including M_{0++} -> 2 m_{eta'}^+) the eta' amplitude converges to A with O(1) separation from BC/BD and cusp B, fails four spectral tests against BD, and sits strictly inside int(I_3) in Regimes I-II and on the certified Regime III subsets (c_{0,0} >= 0, g_3 in (-2.219, +0.344) or (x_0, g_3) in [0, 2] x [-0.15, +0.15]). Open: Regime III outside those subsets (c_{0,0} < 0 or g_3 in [+0.344, +9/8], incl. g_3^{BW} -> 9/8), N_c = O(1) near threshold, and I_K (K >= 5; Regime II in I_4).

Which open part does this address?: Answers the large-N_c asymptotic regime of PC-4186 in (c_{0,0}, c_{1,0}, c_{0,1}) and the higher-spin spectrum/residue matching against edge BD (conditionally on standard large-N_c confining QCD hypotheses), backed by unconditional exact all-spin dispersive bounds and zero-quadrature unitary primal interiority theorems.

Earlier submissions this builds on: None.

Claim: partial result

Checker verdict: no checking program for this problem

Materials: <PLACEHOLDER: link to proof.md, verify.py, check_output.txt, README.md, and log.md>

Sources used:
- https://doi.org/10.1103/h98h-5fcr
- https://arxiv.org/abs/2605.06613
- https://arxiv.org/abs/1708.06765
- https://arxiv.org/abs/2011.02957
- https://arxiv.org/abs/2106.10257
- https://arxiv.org/abs/2207.12448
- https://arxiv.org/abs/2210.01502
- https://arxiv.org/abs/2509.14170
- https://arxiv.org/abs/hep-ph/0007101
- https://arxiv.org/abs/2106.00364
- https://arxiv.org/abs/2302.10514

Tools used: <PLACEHOLDER: specify runtime environment, AI assistant(s), and Python / python-flint versions>

AI trajectory: <PLACEHOLDER: link to or attach full AI trajectory>

Contributors: <PLACEHOLDER: list contributor names, affiliations, and roles>

Notes: Theorems 1-3 are unconditional exact S-matrix theorems certified offline by verify.py (using only Python stdlib fractions/sys and python-flint arb/acb at 60-digit precision, zero uncertified floats, zero assert statements, plus 80 independent rigorous acb.integral partial-wave spot-checks). Theorems 4-5 are conditional on standard nonperturbative large-N_c N_f = 1 QCD hypotheses and include explicit 3D tetrahedron strict-interiority certification for 12 Witten-Veneziano ChPT benchmarks (N_c in {10, 20, 30, 100}, xi in {0, 1/4, 1/2}, setting unknown O(p^6) LECs in c_{0,1} to zero) and exact unitarized threshold Breit-Wigner dispersive integrals. We also document a missing 1/(32 pi) factor in Eqs. (11), (A13), and (G1) of arXiv:2605.06613v1 (restored in Eq. (11) of Phys. Rev. Lett. 137, 241602 (2026)). Replays of verify.py under -W error -I -B, -W error -I -B -O, and -W error -B -s -P -O with PYTHONHASHSEED=11 and PYTHONHASHSEED=22 are byte-identical (check_output.txt). Open parts: Regime III strict int(I_3) membership outside c_{0,0} >= 0, g_3 in (-2.219, +0.344) and [0, 2] x [-0.15, +0.15] (notably c_{0,0} < 0 and g_3 in [+0.344, +9/8], including the threshold Breit-Wigner limit g_3^{BW} -> 9/8), moderate finite N_c = O(1) near M_{0++} -> 2 m_{eta'}^+, asymptotic 4D interiority for Regime II (where c_{2,0} approaches the 1-loop elastic floor at O(1/N_c^4)), and arbitrary higher-dimensional projections I_K for K >= 5.

Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
