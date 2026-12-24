# Work Log — PC-7986 (Finite-matrix origin of the complex Liouville de Sitter entropy)

All timestamps are in UTC. All paths are relative to the submission directory.

## 1. Problem Intake and Prior-Art / Collision Checks

- **2026-12-24T01:40Z** — Read the authoritative PC-7986 (PC-007986) statement ( https://openrsi.foundation/openrsi-physics/#commons/p/PC-7986 ): status `open`, verification `expert`, no official checking program, no milestones.
- **2026-12-24T01:41:44Z–01:42:30Z** — Read-only GitHub issue search on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-7986" OR "PC-007986"`: 0 issues.
  - `"2609.19454" OR "2501.01486" OR "2410.07345" OR "2410.09179"`: 0 issues.
  - An initial ungrouped query `"complex Liouville" OR "two-matrix" "de Sitter"` returned 50 generic de Sitter issues due to operator precedence; replaced by four separate queries: `"complex Liouville"` (0), `"Liouville string"` (0), `"two-matrix" "de Sitter"` (0), and `"microscopic realization of dS"` (0).
- **2026-12-24T01:41:47Z** — HTTP HEAD on `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` returned HTTP 200, `content-length: 14908764`, `last-modified: Thu, 24 Dec 2026 01:19:18 GMT`, `etag: "6b2c7316-e37d5c"`.
- **2026-12-24T01:43:17Z** — INSPIRE-HEP citer and keyword queries (initial query accidentally passed the arXiv ID string instead of numeric `control_number`, returning 16 unrelated 1976–1995 papers; corrected to numeric `control_number`):
  - `2609.19454` (record 3204810): 6/6 citers.
  - `2501.01486` (record 2864860): 76/76 citers.
  - `2410.07345` (record 2838957): 47/47 citers.
  - `2410.09179` (record 2839692): 37/37 citers.
  - `ft "complex Liouville string" or t "complex Liouville"`: 95 total, 30 most recent retrieved.
  - All 118 unique records reviewed; none constructs a finite-N two-matrix integral for the CLS spectral curve or resolves the finite-N origin of `N_eff`. Related context noted: `2609.00517v2` (topological recursion on infinite ramification loci; abstract inspected, not used in proofs), `2607.19462`, `2606.26241`, `2505.23891`, `2501.17091`, `2510.17728`.
- **2026-12-24T01:45:16Z–01:45:57Z** — Registry and preprint-index checks:
  - Physics Commons accepted contributions snapshot (`14908764` bytes, `3319` solutions): 0 matches for `\bPC-0*7986\b`, 0 phrase matches.
  - AIRR index snapshot (`7917942` bytes): 0 matches.
  - Palomar (`trust=all`): `complex Liouville` returned 5 unrelated entries (`PALOMAR-2026-12-21-000094`, `PALOMAR-2026-12-19-000126`, `PALOMAR-2026-12-18-000089`, `PALOMAR-2026-12-04-000041`, `PALOMAR-2026-11-22-000020`); `Liouville string`, `complex Liouville de Sitter`, `PC-7986`, `2501.01486`, `2609.19454`, and `2410.07345` each returned 0; `recent.json` (`657953` bytes) returned 0 matches.
  - `mathpreprints.org`: prior listing snapshot (`2253349` bytes) had 10 unrelated keyword hits (Anosov/Liouville entropy, Liouville function, Liouville average); live `sitemap.xml` (`39606` bytes, `429` URLs) had 3 new URLs (`u/davegoel/lean/repulsive-hubbard-two-holes-bind/`, `DZRNS.CQTFG/`, `ZQKPK.GLXHJ/`), all on Hubbard models (unrelated).
  - Zenodo: `"complex Liouville" AND (matrix OR "de Sitter" OR entropy OR string)` returned 4 unrelated records (19465981, 19465810, 19465533, 24999456); `"PC-7986" OR "PC-007986"` returned 0; `"2609.19454" OR "2501.01486" OR "2410.07345"` returned 1 unrelated record (24999456).
  - LeftToSolve: `complex Liouville` returned 29 (7 with Liouville in title, all unrelated: Sturm-Liouville, LQG, etc.); `Liouville string` returned 1 unrelated (`mo-449856`); `2609.19454` (171 total, 30 returned), `2501.01486` (53 total, 30 returned), `2410.07345` (49 total, 30 returned), and `PC-7986` (76 total, 30 returned) had 0 matching titles in the returned 30.
  - `aixiv.online`: `robots.txt` disallows `/search` (not queried). Live `sitemap.xml` contained `19347` total URLs and `19163` `/abs/` URLs (compared with `19344` total and `19160` `/abs/` in the prior snapshot); the 3 new `/abs/` pages (`2612.09689`, `2612.09693`, `2612.09694`) were fetched and are unrelated (reaction networks, ERK, container-ship). Web search for `site:aixiv.online "Liouville" "matrix"` returned 0 hits.
  - `hexagonmath.org`: `robots.txt` disallows `/search` (not queried). Live `sitemap.xml` listed 6 sub-sitemaps (0 `/abs/` URLs directly); `sitemap/2612-1.xml` had `1818` URLs compared with `1725` in the prior snapshot (`118` added URLs were not individually fetched; sparse-indexing caveat applies). Web search returned only unrelated `2611.01210v1` ("Reflected Liouville correlations and joint smoothness laws") and a Liouville-function result.
  - OpenAlex and Semantic Scholar: both returned HTTP 429 (rate-limited; not bypassed).
  - General web searches (8 queries covering complex Liouville string, Chebyshev approximations, finite-N two-matrix integrals, resurgence/non-perturbative effects, and Boutroux/S-curves): no prior resolution found.
- **2026-12-24T01:45Z–02:00Z** — Primary-source retrieval (arXiv `/abs` and `/pdf` only, paced at least 15 s apart per `robots.txt`) and Crossref `filter=updates:` checks:
  - `scipost.org` returned an automated anti-bot verification page (3837-byte HTML); those responses were discarded and not bypassed, and arXiv PDFs were used instead.
  - Crossref `filter=updates:` returned `0` for `10.21468/SciPostPhys.18.4.131`, `10.21468/SciPostPhys.18.5.154` (after retrying an initial timeout), `10.21468/SciPostPhys.19.2.034`, `10.1088/1126-6708/2003/01/051`, `10.1088/1126-6708/2006/12/053`, and `10.1007/s002200200663` (an initially misguessed Springer DOI resolved to a different paper and was replaced by the DOI on `nlin/0108049`).
  - Verified minor misprints directly on PDF page images: `arXiv:2501.01486v1` p. 60 Eqs. (C.3) and (C.5), and `arXiv:2410.09179v2` pp. 34–35 Eq. (4.5) first line (`e^{+S_0/2}` vs `e^{-S_0/2}` required by its second line).

## 2. Mathematical Development and Abandoned Approaches

- **2026-12-24T02:00Z–02:35Z** — Exploratory derivations and proofs of Theorems 1–3; recorded the following rejected/abandoned attempts:
  1. *Borel–Carathéodory/Montel no-go assuming only locally uniform convergence of `r_N - h_N` on the open upper half-plane:* false by Runge's theorem (taking `r_N = 0` and polynomial `h_N` approximating `y` on `Im E >= 1/N`). Replaced by vague/distributional convergence and the planar identity-theorem plus continuous boundary-value argument in Theorem 1(a).
  2. *Taylor truncation of `cos(sqrt(w))`:* introduces spurious complex branch points near the Szegő curve that complicate topological recursion convergence. Replaced by opposite-sign Chebyshev polynomials `T_K(1 - pi^2 zeta / (2 sigma K^2))` and `T_K(1 + pi^2 sigma zeta / (2 K^2))` (Theorem 3), whose branch points are all real and explicit and whose `(K-1)(K-2)/2` nodes have no spurious elements.
  3. *Symmetric macroscopic background `g(u) = -f(1/u)`:* gives `[u^{-1}] g f' > 0` (wrong sign for `Y = V_1'(X) - 1/X + O(X^{-2})`). Replaced by the asymmetric pair `f_d, g_d` with `c_1 in {d, 2d}` and `c_2 = 1/8` (Theorem 4), giving `A_d = -[u^{-1}] g_d f_d' > 0` and avoiding accidental coincidence of intermediate zeros of `X'` and `Y'`.
  4. *S-curve trapping strip `-pi < v - sigma u < -pi/2` and monotonicity `u'(s) > 0`:* fails numerically at `sigma = 0.05` and `sigma = 20`. Replaced by `-pi - arctan(sigma) < v - sigma u < -arctan(sigma)`, proved for all `sigma > 0` via an exact bilinear trigonometric identity and giving global simplicity directly (Theorem 2(b)).
  5. *Claiming an HCIZ normal-matrix lift for general non-factorized `kappa_{k,l}`:* `det(exp(N lambda_i mu_j))` mixes contour indices across permutations. Restricted the HCIZ lift and exact matrix-level master loop equation (5.24) to factorized (rank-1) contour chains (and fixed-sector products), proving exact biorthogonal integration-by-parts identities (5.25) for general `kappa`.
  6. *Claiming `kappa_2(sigma) > 0` for all `sigma > 0`:* false (`kappa_2(1)` lies in `(571, 572)`, whereas `kappa_2(sigma)/N_0(sigma) ~ -(pi^3/24) sigma^3` as `sigma -> inf` and `-(pi^3/24) sigma^{-3}` as `sigma -> 0^+`). Replaced by the exact closed form (7.3), `kappa_2(1)`, and the exact asymptotic.
- **2026-12-24T02:35Z–03:07Z** — Completed `proof.md` (Sections 5–8 and References), including:
  - Shifted 2D complex-saddle Laplace proof (via Banach contraction) for linear independence of the `d^2` moment functionals, avoiding oscillatory-phase gaps from lower-order terms.
  - Quantitative holomorphic Morse lemma (Lemma 6.1), weighted-norm induction for `(K, eps) -> K`, and uniform `y_K` lower bound for `K -> inf` (Theorem 5).
  - Exact residue-theorem proof of `N_1(sigma) - N_1(1/sigma)` (Theorem 6(b)), catching and fixing a sign in the convex-split formula in Theorem 2(c) (`(1 - lambda) y_+ + lambda y_-`), the `O(sigma)` purely imaginary remainder in `partial_z A(z_pm, 1; sigma)` in Theorem 6(b)(3), the `eps (sigma K^2 + 3)^2 <= 1/4` threshold in Theorem 4(c), and the `+i t_2` sign in the `sin(pi(w_+ + eps))` expansion (which cancels in `r_+ + r_-` but was aligned in both `proof.md` and `verify.py`).
  - Set claim strictly to `partial result` because convergent-integral `(d_N + 1) x (d_N + 1)` Riemann–Hilbert / steepest-descent concentration on the genus-0 saddle, `Z_N != 0` for every `N` on a specific chosen non-real contour, and the local scaling kernel at `E_0` are not proved.

## 3. Verification Runs and Final Collision Re-Check

- **2026-12-24T02:39:59Z** — First run of `verify.py` exited 1 at the thimble quadratic-form check because `sympy.simplify` did not expand `exp(3*I*pi/4)` without `.rewrite(sp.cos)`. Also checked `python-flint` 0.9.0 `acb.integral` keyword (`rel_tol`, not `reltol`) and tightened the `V_1`/`V_2` subinterval tiling (16 and 64 subdivisions per unit, `m_terms = 35`) to eliminate interval overestimation.
- **2026-12-24T02:50:55Z** — Second run passed sections 1–4 and exited 1 in section 5 because `rem_y` at `|Y| = 40` exceeded `5/12`; replaced the threshold with `5/8` (leaving `5/6 - 5/8 = 5/24` for the `Y^6` tail bound), added symbolic checks for the `w = i k / sigma` residue duality, `N_0 N_1` and `rho_1(E_0)` limits, `kappa_2 / N_0` leading term, `B_{r,s}^2`, and Remark 2.2, and aligned `f2` to `+i t_2`.
- **2026-12-24T03:04:44Z–03:06:17Z** — Four clean-directory replays of `verify.py` (Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0; single-threaded, `ulimit -v 1572864`):
  1. `python3 -W error -I -B verify.py`
  2. `python3 -W error -I -B -O verify.py`
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`
  All four exited 0 with 0 bytes on stderr, `ALL CHECKS PASSED (total require() calls: 4411)`, and byte-identical stdout saved to `check_output.txt` (SHA-256 `64e40fea4bd88aec600b2f936a5d3ecec765967b6f35f84016beb39e72df0121`).
  Key certified values: `A_5 = 5523/4`; `N_0(1) = [84.9081312877866539 +/- 6.0e-19]`; `kappa_2(1) = [571.344383287339211 +/- 1.61e-16]`; `N_1(R; [0, gamma_0]) = [0.03369370096 +/- 3.59e-12]`; `N_1(Gamma_+; [0, gamma_0]) = [-0.3928210817 +/- 7.58e-12] + [-0.5591091321 +/- 7.14e-12]j`; `N_1(Gamma_sym; [0, gamma_0]) = [-1.188610911 +/- 1.46e-10]`.
- **2026-12-24T03:04:50Z–03:05Z** — Final collision re-check: `gh issue list -R OpenRSI-Foundation/physics-commons --state all --search '"PC-7986" OR "PC-007986"'` returned 0 issues. Live HEAD on `commons_contributions.json` returned HTTP 200, `content-length: 14908764`, `last-modified: Thu, 24 Dec 2026 01:19:14 GMT`, `etag: "6b2c7312-e37d5c"`; because the ETag differed from the earlier HEAD, the live file was freshly downloaded and scanned (`14908764` bytes, `3319` solutions, 0 `\bPC-0*7986\b` matches, 0 phrase/arXiv-ID matches).
- **2026-12-24T03:09Z–03:10Z** — Extracted all display and inline LaTeX math from `proof.md` (111 display, 3150 inline; 85 unique equation tags, 0 missing internal equation references) and `README.md` (0 display, 81 inline) — 111 display and 3231 inline expressions total — and compiled with `pdflatex` (pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026, `-interaction=nonstopmode -halt-on-error`): exit 0, 61 pages, 395068 bytes, 0 LaTeX/package warnings, 0 missing characters. Also corrected the generic spectral-curve genus note in Section 8 from `(d_N - 1)^2` to `d_N^2 - 1` (verified against `arXiv:2410.07345v2`) before compilation, and verified every table enclosure in `proof.md` matches `check_output.txt` verbatim.
