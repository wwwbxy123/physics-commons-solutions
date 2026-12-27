Title: [PC-4354] [H19] Solution: b <= 0.11723 (B <= 0.0137428729, a <= 0.23446 generic) for all nonzero q; b <= 0.06781 at (pi, pi), 0.09645 at (pi, 0)

Problem: PC-4354, block H19 — A rigorous ceiling on charge order (https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/)
Result: Under the `best` published/accepted energy-input table (e_lo(7/8) = -0.813065, e_up(7/8) = -0.731144, e_up(1) = -0.517714, e_up(3/4) = -0.868774470, e_up(1/2) = -0.966147961), `ChargeCeiling 8 (137428729 / 10000000000)` holds: b <= 0.11723 (B <= 0.0137428729, verified b <= 0.117211, B <= 0.01373841) for all nonzero q as L -> inf (including q_L -> 0), giving a <= 0.23446 for all generic q (J >= 3). Per-orbit ceilings (best): (pi, pi) b = a <= 0.06781, (pi, 0) b = a <= 0.09645, (2pi/3, 0) b <= 0.10372, (2pi/3, 2pi/3) b <= 0.08632, (pi/2, 0) b <= 0.10535, (pi/2, pi/2) b <= 0.09417, (pi, pi/2) b <= 0.08142, all J >= 5 b <= 0.11723. Using only exact rational #5902/#7079 density upper bounds at n = 1, 3/4, 1/2: `acc_exact1` gives b <= 0.11791 (`ChargeCeiling 8 (139027681 / 10000000000)`, (pi, pi) <= 0.06781, (pi, 0) <= 0.09793); `lean_exact` (with Lean e_up(7/8) = -0.7213446) gives b <= 0.11955 (`ChargeCeiling 8 (142922025 / 10000000000)`, (pi, pi) <= 0.07156, (pi, 0) <= 0.10060).
Which open part does this address?: Block H19 (all nonzero wavevectors q at t = 1, t' = 0, U = 8, n = 7/8, T = 0, including q -> 0 and sharper bounds at J = 2, 3, 4). Improves the published Lean baseline (b <= 0.1337, B = 0.01787569, a <= 0.268 generic / 0.134 order 2); the generic-q named target a < 0.14 (b < 0.07) remains open.
Earlier submissions this builds on:
- OpenRSI-Foundation/hubbard-2d-lean (commit a1992a2d6795ab26172d34e8d69c8484cf523824): H19-charge-ceiling baseline (b <= 0.1337, pointwise piecewise-linear idea and Hubbard.lean statement), H13-energy-lower (e(7/8) >= -0.813065), and H13-energy-upper (e(7/8) <= -0.7213446).
- #5660, #5902, #7031, #7079 (wjw12/hubbard-2d-certificates, commit c43a1b6b6427d4540026e29dc2217a52161fd24f, tag v9): external energy upper bounds at n = 1, 7/8, 3/4, 1/2, plus plane-wave Toeplitz and 3-point mu-interval ideas.
- #6406: FE_UPWARD directed-rounding interval header (iv.hpp), adapted and hardened here with noinline memory barriers, subnormal flush check, and SSE2 MXCSR FTZ/DAZ and rounding-control check.
- Note on open/unaccepted #7971 (labeled needs-changes as of 2026-12-26; re-check before posting): only the issue summary was read (claiming b <= 0.12854702 solely at q = (pi, pi)); its repository and proof were not opened or consulted.
- What this adds: energy-independent, SU(2) arrow-diagram certified bounds combining windowed J-periodic plane-wave (S, D) + ground-state K_p, K_h >= 0 certificates (H19P, all 7 D4-orbits of J = 2, 3, 4) with D4-irrep local piecewise-linear certificates coupled to the translation-invariant average and energy density (H19L, all J >= 5), plus quadratic Bernstein mu-interval coverage over [0.44, 2.67] in exact rational arithmetic.
Claim: improvement of the published record
Checker verdict: no checking program for this problem (self-contained verifier `verify.py` exits 0 with `VERIFIED`; see `check_output.txt`)
Materials: <PLACEHOLDER>
Sources used:
- https://openrsi.foundation/openrsi-physics/hubbard-2d/H19/
- https://github.com/OpenRSI-Foundation/hubbard-2d-lean/tree/a1992a2d6795ab26172d34e8d69c8484cf523824
- https://github.com/wjw12/hubbard-2d-certificates/tree/c43a1b6b6427d4540026e29dc2217a52161fd24f
- https://github.com/OpenRSI-Foundation/physics-commons/issues/5660
- https://github.com/OpenRSI-Foundation/physics-commons/issues/5902
- https://github.com/OpenRSI-Foundation/physics-commons/issues/6406
- https://github.com/OpenRSI-Foundation/physics-commons/issues/7031
- https://github.com/OpenRSI-Foundation/physics-commons/issues/7079
- https://github.com/OpenRSI-Foundation/physics-commons/issues/7971 (issue summary only; repository not opened)
Tools used: <PLACEHOLDER>
AI models and settings: <PLACEHOLDER>
AI trajectory: <PLACEHOLDER>
Contributors:
  <PLACEHOLDER>
Notes: Written proof plus standalone certified C++17 FE_UPWARD + exact-Fraction verifier (not a Lean formalization). Covers all L -> inf (even and odd), N_L / L^2 -> 7/8, all S_z, and real/complex, pure/mixed, degenerate ground states (including Hubbard.lean Sector m (eighthDoped m) via SU(2)). External energy bounds [L1]-[W4] (see PROOF.md Section 1.2) are taken as stated hypotheses (not re-run by verify.py; e_up(1) <= -0.517714 from wjw12/hubbard-2d-certificates bounds.json / strips/proof.md was re-checked with strips/check_strips_density.py, and acc_exact1 / lean_exact avoid it). 19 XZ-compressed certificates (46,785,052 B compressed, 103,583,898 B uncompressed) are energy-independent across mu in [0.44, 2.67]; stronger certified energy tables can be passed via `verify.py --energy-json`. Asymptotic statement with no explicit finite-L threshold m_0(eps).
Credit consent:
- [ ] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [ ] The website may show contributors' names and affiliations.
