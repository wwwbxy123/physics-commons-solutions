# Work Log — PC-7548

Problem: PC-7548 (PC-007548), "Complete positivity after renormalization in postquantum classical gravity"
Page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7548
All timestamps are UTC. All paths are relative to the submission package or refer to public URLs.

## 2026-12-23T22:02Z — Setup and problem review
- Read the authoritative statement of PC-7548 (field: gravitation / quantum-gravity, tier: research_frontier, evidence: E3, status: partially_resolved, verification: expert, no checking program).
- Noted the three catalog sources: arXiv:2402.17844 (posed), arXiv:2605.05375 (progress), and Phys. Rev. X 16, 031007 (2026), DOI 10.1103/2rcd-dzcf (restated as open).

## 2026-12-23T22:03Z–22:07Z — Prior-art and collision checks
- Physics Commons contributions list ( https://openrsi.foundation/openrsi-physics/data/commons_contributions.json ): HTTP 200 HEAD, Content-Length 14671633 bytes (Last-Modified 2026-12-23T21:46:56Z), matching the 3,283-solution snapshot; 0 matches for PC-7548 or PC-007548. Distinct accepted entries mentioning Oppenheim or Weller-Davies: #2776 (PC-3954, canonical classical-quantum gravity with conditional Einstein constraints), #4374 (PC-9611, rigid-clock instrument), #3217 (PC-7549, repeated momentum measurement with re-preparation), #1899 (PC-4, local discriminators); none address perturbative renormalization or pole prescriptions of pure postquantum classical gravity (their external repositories were not opened).
- GitHub issues (OpenRSI-Foundation/physics-commons, read-only, state=all):
  - `"PC-7548" OR "PC-007548"`: 0 hits.
  - `"2402.17844"`: 0 hits.
  - `"2605.05375"`: 1 hit (#2776, PC-3954, closed, distinct).
  - `"2302.07283" OR "2rcd-dzcf"`: 1 hit (#2776, PC-3954, closed, distinct).
  - `"postquantum" gravity`: 1 hit (#4374, PC-9611, closed, distinct).
  - `"Oppenheim" "Weller-Davies"`: 2 hits (#2776, #1899, both closed and distinct).
  - `"complete positivity" renormalization gravity`: 0 hits.
- Palomar registry ( https://data.palomar-registry.org/api/v1/results with `trust=all` and `recent.json`, 649514 bytes): 0 hits across 7 queries (`postquantum gravity`, `Oppenheim Weller-Davies`, `postquantum renormalization`, `2402.17844`, `2605.05375`, `stochastic gravity renormalization`, `classical quantum gravity positivity`) and 0 keyword matches in `recent.json`.
- AIRR index: 10 entries matched `oppenheim`, `classical-quantum`, or `complete positivity`; all inspected and unrelated (quantum information, expanders, Choi maps, epidemiology, catalysis).
- mathpreprints.org: 420 paper entries checked (422 sitemap URLs including the 2 non-paper URLs `/` and `/u/davegoel/`: 418 in the index plus 2 newly added entries WLWHW.CSJJW and FGCCZ.WNDZQ inspected directly); 0 relevant.
- LeftToSolve API: `postquantum` 0; `Oppenheim` 1 (unrelated, PPAD/PLS); `Weller-Davies` 17 (Davies substring, unrelated); `stochastic gravity` 1 (unrelated, Brownian map); `7548` 3 (unrelated).
- aiXiv ( https://aixiv.online/search ): 4 queries (`postquantum gravity renormalization`, `Oppenheim Weller-Davies`, `2402.17844`, `2605.05375`); top 30 results inspected, 0 relevant (Oppenheim matches were Kaufman-Oppenheim, Oppenheim-Schur, Born-Oppenheimer). Note: these requests ran at 2026-12-23T22:02:21Z and 2026-12-23T22:04:55Z, prior to the 2026-12-23T22:49:27Z check showing that aixiv.online/robots.txt lists `Disallow: /search`; they were not repeated afterward.
- Hexagon ( https://hexagonmath.org/sitemap.xml and public abstract pages, respecting robots.txt): inspected 2611.00594v1 (Sperzel, spontaneous X-rays / XENONnT bound on Gaussian covariant CQ gravity), 2611.00499v1/v2 (double-pulsar drag), 2611.00327v4 (entanglement in Diosi-Penrose), 2612.01075v1 (viscous dissipation), and 2611.01387v1 (barycentric closure); all distinct from pure-gravity perturbative renormalization and pole prescriptions.
- Zenodo API: checked `postquantum AND gravity AND (renormalization OR renormalisation OR positivity OR "pole prescription")` (10 hits), `Oppenheim AND gravity AND renormalization` (1 hit), `Oppenheim AND (Sajjad OR Grudka OR renormalisation) AND gravity` (2 hits), `"2402.17844" OR "2605.05375" OR "2302.07283"` (3 hits), `"Weller-Davies" AND gravity` (19 hits), `"PC-7548" OR "PC-007548"` (0 hits), and all 7 gravity records by M. Petrov. Distinct related unrefereed preprints: 10.5281/zenodo.21929154 (static transverse-current sign obstruction in matter Feynman-Vernon form), 10.5281/zenodo.22090951 (de Sitter scalar positivity), 10.5281/zenodo.24094125 (LIGO/Virgo/KAGRA scalar-polarization bound), 10.5281/zenodo.21945872 (decoherence floor). None solve PC-7548.
- Semantic Scholar API returned HTTP 429 (not bypassed); covered by INSPIRE-HEP and Crossref.
- Crossref metadata and `filter=updates:` checks:
  - 10.1103/2rcd-dzcf — Phys. Rev. X 16, 031007 (2026-07-15), Oppenheim & Weller-Davies, 0 updates.
  - 10.1103/PhysRevX.13.041040 — Phys. Rev. X 13, 041040 (2023-12-04), Oppenheim, 0 updates (not cited in `proof.md`; only abstract checked).
  - 10.1103/PhysRevD.110.084052 — Phys. Rev. D 110, 084052 (2024), Diosi, 0 updates (not cited in `proof.md`; only abstract checked).
  - 10.3389/fphy.2018.00077 — Front. Phys. 6, 77 (2018-08-14), Salvio, 0 updates.
  - 10.1007/JHEP06(2017)066 (Anselmi & Piva, 2017, 0 updates) and 10.1103/PhysRevD.16.953 (Stelle, 1977, 0 updates): metadata checked, full texts not opened, omitted from `proof.md` references.
  - 2025-2026 Crossref searches for `postquantum classical gravity renormalization` and `postquantum gravity pole prescription`: 0 solving papers (10.1088/1361-6382/aec754 is classical RG for the post-Minkowskian two-body problem).
- INSPIRE-HEP citing-paper checks (using `control_number`):
  - arXiv:2402.17844 (recid 2762923, 17 citations, all 17 checked; latest version v3, 2024-12-09, unrefereed).
  - arXiv:2605.05375 (recid 3152739, 2 citations, all 2 checked; latest version v2, 2026-09-17, unrefereed).
  - arXiv:2302.07283 (recid 2632808, 40 citations, all 40 checked; latest arXiv version v3, 2025-07-22; published as Phys. Rev. X 16, 031007, 2026).
  - arXiv:2404.07723 (recid 2776371, 14 citations, all 14 checked; v2, 2024-10-22).
  - arXiv:2511.10738 (recid 3083496, 5 citations, all 5 checked; v1, 2025-11-13, unrefereed, Oppenheim & Panella, "Diffusion in the stochastic Klein-Gordon equation").
  - arXiv:1811.03116 (recid 1702680, filtered 2025+ citers, 52 total, top 50 most recent checked), plus 2025+ author queries for Oppenheim, Sajjad, Weller-Davies, Morris, and title query `postquantum` (2024+).
  - Also read arXiv abstracts for 2611.38148, 2611.24227, 2603.26075v2, 2603.29230v2, 2610.10980, 2609.22890, 2606.31678, 2610.07422, 2611.17642, and 2401.05514.
- Primary sources opened:
  - arXiv:2402.17844v3 (TeX and 33-page PDF), arXiv:2605.05375v2 (TeX and 44-page PDF), arXiv:2302.07283v3 (TeX and 24-page PDF), arXiv:2511.10738v1 (TeX and 47-page PDF), and (at 23:00Z) arXiv:1804.09944v2 (PDF, Eqs. (2.8), (3.15), (3.21) checked; publisher PDF not opened).
  - Publisher PDF https://journals.aps.org/prx/pdf/10.1103/2rcd-dzcf returned HTTP 403 (Cloudflare challenge); not bypassed. Only the arXiv:2302.07283v3 TeX/PDF was opened.
  - Verified equation numbering in arXiv:2605.05375v2 compiled PDF and HTML ( https://arxiv.org/html/2605.05375v2 ): Appendix A.4 retarded-advanced prescription is PDF Eq. (A50) = HTML Eq. (152); Appendix C preferred-frame inverse diffusion matrix is PDF Eq. (C1) = HTML Eq. (194).

## 2026-12-23T22:08Z–23:02Z — Derivations, exploratory symbolic checks, and corrections
- Derived and checked from scratch in exact SymPy (signature `(-,+,+,+)`):
  - Exact SVT linearization retaining the scalar boundary term `-4 alpha k^2 d_t(psi dpsi)`, the free-final-data witness `psi(t) = t sin(k t)` (strictly negative at `k T = pi/4 + n pi`, `n >= 1`), the pointwise sum-of-squares form of `(D_2^{-1})_A` for `alpha > 4 beta, c_1 > 0` (plus the unit-interval coercivity estimate for `alpha/4 <= beta < alpha/3` with boundary term), and `C^2 = 8(E^2 - B^2) = (Box H)^2 - 4 k^2 d_t(H dH)` for TT modes.
  - Theorem 1: self-contained `D'(R^d)` stationary no-go (using local smoothing, `|F(x)| <= F(0)`, and `sin/cos` cutoff splitting, covering conditional PSD of any finite order), polynomial-adjugate gauge-fixing independence for `J_TT` and `J_s`, exact `eps -> 0^+` limits of `G_MF` and `G_RA` (confirming zero `delta(w +- k)` anomaly in `Fp(1/p^4)`), explicit Schwartz witnesses, and the Feynman/anti-Feynman imaginary 1-loop counterterm (`(-41 alpha + 48 beta)/(60 alpha)` in the `S^2`-averaged pure-TT truncation; `d alpha / d tau = 133 i / 5` from Salvio Eq. (3.15)).
  - Theorem 2: `SO^+(1, d-1)` boost-eigenvector classification (with `SO^+(1, d-1) x R_{>0}` smoothing for distributional kernels), `C_c^oo((0, T) x R^{d-1})` unboundedness via `p^4 P^{(2)}`, and timelike-restricted 1-loop `V_+ + V_-` convolution (`Lambda^5/Q` cutoff divergence; `I_1212 = -I_0101 = -2 pi M^5/15` in dim-reg for `rho_2 = 0`).
  - Theorem 3: exact `G_sym * G_sym` closed loop (`-1/(32 pi)` at timelike `q`, plus the `eps^2 G_MF` defect term adding another `-1/(32 pi)` to give `-1/(16 pi)`), multiplicative-noise measure check `f(l_0) = sqrt(1 + 2 l_0)/(1 - l_0)`, exact `V_3(Q, w, k)` by two independent methods, exact `G_MF` 1-loop 1PI TT self-energy pole `-Q^6/(128 pi^2 eps) + 7 eps Q^2/(320 pi^2) - eps^3/(30 pi^2 Q^2)` (with `Q`-polynomiality of all TT-SV, SV-SV, `S_4`, and Poisson-gauge FP diagrams), and `G_sym`-prescribed TT Jacobian subtraction leaving `-eps^3/(96 pi^2 Q^2 delta) + eps^5/(60 pi^2 Q^6 delta)`.
  - Theorem 4: exact 1-loop TT tadpole (`-t Lambda^3 / (6 pi^2 alpha)` for `G_00`, traceless `w = 1/3` radiation), exact 1-loop `Lambda^3` light-cone noise covariance and damped `G_RA` `arctan` kernel, Agmon exponential decay (Lemma 4.1), full-metric `L_{x_2}` time-gap + `w(T_0) = (1/2) rho''(T_0)` proof (and `gamma`-rescaling + symmetric-shift parity cancellation of the nominal `O(k)` Case 2 term for damped `G_RA` at every `gamma > 0`), all-`n` cumulants (equilateral 3-TT average `3/35`), and universal non-causal `[0, T]` lower bounds (`T/6` and 9-bump `codim <= 4` block-covariance argument).
  - Theorem 5: exact 1-loop dim-reg values at `q_0 = 0` (`TT_12 = -2143/5040`, `V_01 = -701/1680`, `G_00 = +173/630`, `trace = +17/36`; combined `V_tot(r)` and `TT_tot(r)`), companion 2-field damped nonlinear sigma model 2-loop `q^4/delta` poles (`-1/(640 pi^2)` and `-1/(240 pi^2)`), and regulator-independent Cauchy-Schwarz/Bessel theorem (with `Delta^2 P^{TT}` compact-support approximation and `sigma^2(f) = 0` unconditional cases).
- Notable discarded/corrected intermediate hypotheses:
  - Corrected an early hand-check suggesting a 1-loop `1/delta` pole in `G_RA * G_R`: both `G_RA * G_RA` and `G_RA * G_R` are even in `k` at fixed `gamma`, so `G_RA` has only odd power-law divergences at 1 loop (unlike `G_MF`, which has `b = eps/(2a)` and a genuine 1-loop `1/delta` pole).
  - Verified that `G_00` (`+173/630`) and `G_MF` `O(eps^{-2})` spacelike `TT_12` (`+289/6720`) and `V_01` (`+193/960`) are positive in dim-reg; only `G_RA`/finite-time `TT_12`, `V_01`, and timelike-restricted `I_1212` are negative.
  - Replaced a 1-field `phi^2 (grad phi)^2` 2-loop model (field-redefinable to free) with the non-flat 2-field `(1 + g phi^2)(grad chi)^2` model (`K(0) = -g != 0`), explicitly labeled as a companion model.
  - Replaced a naive `c_1 -> oo` argument for TT-SV in `G_MF` with the exact `Q`-polynomiality contour proof valid for all `c_1 > 0, beta < alpha/3, eps > 0`.
  - Replaced a single-mode `e_0` Feynman `S_4` calculation (`-5/4`) with the full 5-mode `S^2`-averaged `S_4` (`(-41 alpha + 48 beta)/(60 alpha)`).
  - Restricted Theorem 4(3) for `(D_2^{-1})_C` to causal MSRJD (since `G^{(1)}[psi]` does not vanish on shell in single-field OM), leaving fixed-background (or time-local) `(D_2^{-1})_C` single-field OM covered by Theorem 5(3).
  - Replaced a rank-1 projection attempt for the universal non-causal `[0, T]` variance bound (which can vanish for opposite off-diagonal blocks) with the 9-bump `C_k >= 0 oplus sigma_k^2 P_{S_k}` (`codim S_k <= 4`) argument.
  - Avoided slow `sympy.series(..., oo)` and unexpanded trigonometric integrals in favor of denominator clearing, polynomial division, and Gegenbauer expansion.

## 2026-12-23T23:03Z–23:31Z — Standalone verification and clean-directory replays
- Wrote `verify.py` (stdlib `sys` + `sympy`, no user-level floating-point literals or operations, though SymPy may invoke internal constant-only numerical helpers; zero `assert` statements, strict `require()` checking `type(cond) is bool` and raising `RuntimeError`).
- First run caught a hand-copied constant `-15/128` instead of `-5/128` for the `x^2` coefficient of `a(x)^5 = ((1 + sqrt(1 + x))/2)^{5/2}` (note `p(p - 6)/128 = -5/128`; the symbolic `c_{-3}` result was unaffected). Fixed `-15/128` to `-5/128` in `verify.py` and `proof.md`, and added checks for the `G_MF` defect term `1/(16 a^2)` and the Jacobian-subtracted nonlocal pole.
- Re-ran `verify.py` from a clean directory (Python 3.13.18, SymPy 1.14.0, single-threaded) under all four invocations:
  - `python3 -W error -I -B verify.py`: `ALL 445 EXACT CHECKS PASSED.` (1m55.052s)
  - `python3 -W error -I -B -O verify.py`: `ALL 445 EXACT CHECKS PASSED.` (1m57.765s)
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`: `ALL 445 EXACT CHECKS PASSED.` (1m38.064s)
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`: `ALL 445 EXACT CHECKS PASSED.` (1m6.099s)
- All four outputs were byte-identical (`sha256`: `62af339308b33062e20fcdc4492eb470f4909b0eac7c2cea1c4970ff9c8c25a6`) and saved to `check_output.txt`.

## 2026-12-23T23:30Z–23:32Z — Pre-freeze collision re-check and packaging
- Re-checked GitHub issues (OpenRSI-Foundation/physics-commons, read-only, state=all, 2026-12-23T23:30:45Z):
  - `"PC-7548" OR "PC-007548"`: 0 hits.
  - `"2402.17844" OR "2605.05375"`: 1 hit (#2776, PC-3954, distinct).
  - `"postquantum" gravity`: 1 hit (#4374, PC-9611, distinct).
- Re-checked https://openrsi.foundation/openrsi-physics/data/commons_contributions.json (HTTP 200, Last-Modified 2026-12-23T23:13:57Z, ETag `"6b2c55b5-e0d56f"`, Content-Length 14734703 bytes, 3,306 solutions): downloaded and verified 0 matches for `\bPC-0*7548\b` and no new postquantum-gravity entries.
- Finalized `proof.md`, `README.md`, `issue_draft.md`, `verify.py`, `check_output.txt`, and `log.md`.

## 2026-12-24T00:43Z–00:58Z — Post-review revisions, hardening, and re-verification
- Revised `proof.md` following an independent technical review (no changes to any theorem's core conclusion, verified constants, or equation tags; `Claim: negative result` retained):
  - Lemma 4.1: added the full two-endpoint boundary term `+4 alpha k^2 [psi(T) dpsi(T) - psi(0) dpsi(0)]` to the integrated scalar action in case (ii), required `H_0^2(0, T) subset V subset H^2(0, T)` with stability under positive `C^oo([0, T])` multipliers, and chose disjoint subintervals of length `ell = min(1, delta_0 k_IR / 3)`.
  - Theorem 1(1) and Theorem 2(1): formulated the one-sided timelike clause in terms of the smoothed real even part `F = G_s * psi * psi` with `c in L^1_loc((-s_1, 0))` and `B(p_*, r_0) subset U` (excluding real `G in S'` directly); stated Hermitian positive type explicitly in Theorem 2(1) and corrected the conserved-tensor projection normalization from `p^4` to `p^8`.
  - Theorem 5(3): defined `sigma^2(f) := alpha_0^{-1} ||f||_{L^2}^2` and `tilde Y` explicitly; stated flat initial data `h(0) = dh(0) = 0`, constant TT coupling `alpha_TT = alpha_0 / lambda`, and time-locality of the completion (covering fixed-background `(D_2^{-1})_C` of arXiv:2605.05375v2 Eq. (C8) and its time-local equivalent `(D_2^{-1})_{C'}` of Eq. (C12), not a metric-dependent time-nonlocal covariantization); and stated the explicit `K_0(f, T_0)` and `K_*(lambda)` thresholds.
  - Additional clarifications and formatting: noted that `alpha < 0` is excluded at the free level on `[0, T]` by Eq. (1.8); clarified the Feynman 1-loop normalization, single-polarization `e_0` note, and `G_{bar F}` RGE sign (`-133 i / 5`); clarified the Gram factorization and `omega = +-E` signs in Theorem 2(3); added `L_{0, t_2}`, `Lambda > Q/2`, per-unit-spatial-volume, `G^{(3)}` tadpole, elliptic SV Jacobian response, and companion-model wording in Theorem 3; noted finite `H^1` variance and Lebesgue decomposition in Theorem 4(5), the `D_TT |chi|^2` prefactor in Theorem 4(4), the `C^4` boundary extension / `[-1, T + 1]` option, constant-coefficient `Lambda`-independent `F_2`, `tilde q_0`, and damped `L_gamma` substitution in Theorem 4(3); noted the scalar boundary term in Theorem 5(1), powers of `n` and `n + 2` in CDR denominators, and Schwartz test functions plus the `omega_1 < 0` branch in Theorem 5(3)(iv)(b); aligned `P(-Box)` in the summary table; removed nested inline-math delimiters inside `\text{...}` spans; and pinned versioned `vN` arXiv URLs across `proof.md`, `README.md`, and `issue_draft.md`.
- Qualified floating-point wording in `verify.py`, `proof.md`, `README.md`, `issue_draft.md`, and `log.md` to state "no user-level floating-point literals or operations" (noting SymPy may invoke internal constant-only numerical helpers). Tightened the scope line and Note (5) in `issue_draft.md`, and clarified the mathpreprints.org paper/URL count and aiXiv `robots.txt` note above (no requests were made to `aixiv.online/search` or `hexagonmath.org/search` during this revision).
- Hardened `verify.py`: rejected Python `float`/`complex` and SymPy `Float` inputs in `require_zero` and `require_eq` prior to subtraction (20/20 guard probes rejected; AST check passed for Python 3.10 and 3.13 with 0 float/complex literals, 0 `assert`s, 0 `try` blocks, and 0 unused locals); fixed the `J_s = +2 G^{(1)}_{00}` comment; removed two unused local symbols (`w`, `uu`); added `x.get(0) == 1` check in `m_sqrt`; added exact quadratic-remainder checks in `eval_tad`; extended `B_G[e_+, e_x]` and `B_G[e_x, e_x]` checks to all 16 components; added individual assertions for `G1 . B_G` and `B_G` components at `q = 0`; and added `u = 1` (4th point) to the equilateral 3-TT check.
- Re-ran `verify.py` from fresh clean directories under `env -i` (Python 3.13.18, SymPy 1.14.0, single-threaded, 0 B stderr, 0 stray files; completed 2026-12-24T00:56:14Z):
  - `python3 -W error -I -B verify.py`: `ALL 476 EXACT CHECKS PASSED.` (167.96 s, max RSS 251,148 KB)
  - `python3 -W error -I -B -O verify.py`: `ALL 476 EXACT CHECKS PASSED.` (126.39 s, max RSS 251,664 KB)
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`: `ALL 476 EXACT CHECKS PASSED.` (87.06 s, max RSS 252,628 KB)
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`: `ALL 476 EXACT CHECKS PASSED.` (110.51 s, max RSS 251,852 KB)
- All four outputs (490 bytes; cumulative counts 61 / 129 / 202 / 305 / 476) were byte-identical (`sha256`: `130614fda26bc8c0a40505a910427824b6f3e86ed7f8272061fb05b9bbc4d65d`) and saved to `check_output.txt`.
- Re-checked collisions before freezing (read-only, 2026-12-24T00:54:11Z): GitHub issues (OpenRSI-Foundation/physics-commons, state=all) returned 0 hits for `"PC-7548" OR "PC-007548"`, 1 hit (#2776, PC-3954, distinct) for `"2402.17844" OR "2605.05375"`, and 1 hit (#4374, PC-9611, distinct) for `"postquantum" gravity`; HEAD on https://openrsi.foundation/openrsi-physics/data/commons_contributions.json returned HTTP 200, Last-Modified 2026-12-23T23:13:57Z, ETag `"6b2c55b5-e0d56f"`, Content-Length 14734703 bytes (unchanged from the 2026-12-23T23:30Z 3,306-solution snapshot with 0 matches for `\bPC-0*7548\b`).
