# Work Log — PC-9107 (PC-009107)

All timestamps are in UTC (2026-12-24). All paths are relative to the submission package directory.

## 2026-12-24T15:27Z–15:32Z — Problem review and initial literature retrieval
- Read the authoritative statement of PC-9107 (`PC-009107`, *Effective-potential coefficient for the chiral condensate on the Veneziano QCD fixed-point branch*, `high_energy / qcd-and-hadrons`, `computational_prediction`, `open_problem`, `E1`, `verification: expert`, no official checking program, no milestones).
- Retrieved and inspected primary PDFs (sequentially paced >= 16 s on `arxiv.org`, using only `/abs/` and `/pdf/` endpoints, converted to text with `pdftotext` 26.07.0 and visually checked key equation pages at high resolution):
  - `2611.18828v1` (Rong, Stamou, Steudtner, 2026, unrefereed posing preprint; Sec. 4, Eqs. (60)–(61), p. 16 image; never used as a premise).
  - `2402.16950v2` (Steudtner, JHEP 05 (2024) 149; Eqs. (3.1)–(3.4), (3.14)–(3.25)).
  - `2605.10635v1` (Maier, Marquard, Schröder, JHEP 08 (2026) 018; Eqs. (3.1)–(3.26), pp. 5–8 images).
  - `PoS(RADCOR2017)025` (Baikov, Chetyrkin, 2018, `https://pos.sissa.it/290/025/pdf`; Eqs. (2.1)–(2.5), (3.1)–(3.8), pp. 3–5 images).
  - `1508.00912v1` (Martin, PRD 92 (2015) 054029; Eqs. (4.34)–(4.39), p. 10 image).
  - `1701.01404v2` (Herzog et al., JHEP 02 (2017) 090; Eqs. (3.1)–(3.7), pp. 8–10 images).
  - `1612.05512v2` (Luthe et al., JHEP 01 (2017) 081; Eqs. (3.4), (4.1)–(4.11), Sec. 6, pp. 6–7 images).
  - `1707.01044v2` (Herzog et al., JHEP 08 (2017) 113; Eqs. (2.12), (4.1)–(4.6), pp. 15–16 images).
  - `1010.1145v1` (Chetyrkin, Maier, NPB 844 (2011) 266–288; Sec. 4, Eq. (26), p. 10 image).
- Retrieval issues encountered and resolved:
  - Initial shell fetch exited 141 (`SIGPIPE` from `pipefail` with `head`); re-ran without `pipefail`.
  - Initial guess of PoS volume URL `302/025` was wrong; resolved via INSPIRE-HEP DOI `10.22323/1.290.0025`, deleted the wrong PDF, and fetched `290/025/pdf` (131,246 bytes).
  - Springer PDF endpoint for `10.1007/JHEP08(2026)018` returned HTTP 503; deleted the HTML error page without bypassing and used `arXiv:2605.10635v1` (later confirmed `v1` is the latest version on `/abs/2605.10635`).
  - `pdftotext` rendered `9/8` as `89` in `1612.05512v2` Eq. (4.5); corrected from the page 6 PDF image.

## 2026-12-24T15:33Z–15:44Z — Additional literature, derivation, and exploratory symbolic checks
- Retrieved and inspected `1703.08558v1`, `2001.11670v1`, `1005.2371v2`, `1106.3494v2`, `2301.04611v2`, `1808.04415v2`, `2003.01742v3`, `1804.10088v1`, `1908.03012v2`, and `hep-ph/9708255v2` (pp. 24–25 images for Eq. (A.1)). (Also downloaded `1204.4432v3`, `hep-ph/0512058v1`, and `1701.06083v1`; not needed or cited in `proof.md`.)
- Derived the fixed-point RG subtraction `c_4 = g0_tilde / (32 pi^2 gamma_m*)`, the all-orders condensate relation `A_MS^pert = (1 + gamma_m*) / (32 pi^2 gamma_m*) * [g0_tilde + (gamma_m*/2) c_tilde]`, the 4D spectral-to-position-space matching formula for `N_O`, and the stationary Legendre transform `C = -sgn(A) (Delta/d) ((d - Delta)/(d |A|))^((d - Delta)/Delta)`.
- Key sign and exponent observations:
  - For `2 < Delta < 3`, `p = 4/(4 - Delta) in (2, 4)` and `q = 4/Delta in (4/3, 2)`.
  - As `eps -> 0^+`, `A_MS = 25/(128 pi^2 eps) (1 + O(eps)) > 0`, so `C(eps) < 0` in the standard 1PI convention (`C_CFT ~ -(3/(2 pi^2)) (4 eps/25)^(1/3)`). Confirmed against the stable free 3D two-component Dirac fermion (`A = 1/(6 pi)`, `C = -2 sqrt(2 pi)/3`, `2301.04611v2` Eq. (21)) and contrasted with `Delta < d/2` operators.
  - Caught and fixed a comment sign slip in the exploratory script (`O_CFT = N_O^(-1/2) mu^(-gamma_m*) O_MS`, not `mu^(+gamma_m*)`; the code formula itself was already right).
  - Noted three printed sign/typo issues in sources: `2605.10635v1` Eq. (3.2) uses the opposite condensate sign to `1508.00912v1` and `2001.11670v1` Eq. (4.1); `PoS(RADCOR2017)025` Eq. (3.2) omits `1/(16 pi^2)` in `gamma_00`; `1707.01044v2` Eq. (4.6) prints `-8.477010` for `n_f = 5` whereas exact Eq. (4.5) gives `-8.4770995993` (matching `1010.1145v1` Eq. (26) for all `n_f`).
  - Noted `2001.11670v1` Eq. (4.11) cites a 2019 Maier–Marquard private communication, so it is not independent of `2605.10635v1` (unlike `1508.00912v1` Eq. (4.39) and the `n_h = 0` terms of `2001.11670v1` Eq. (4.10)).
- Ran exploratory SymPy computations: all 34 initial input cross-checks passed; `1010.1145v1` Eq. (26) matched at all 4 loops; general-colour `z2^1 = 0`, `z4`, and `z6` identities passed; discovered that factoring out `gamma_m*` removes the unknown 6-loop `b_{5,0}` from `G_tilde`, `G_MS`, `Phi_tilde`, and `Phi_MS` through full N4LO (`O(eps^4)`), and that all 5 coefficients of `G_tilde` are positive.
- One exploratory Padé script exited 1 (`AttributeError` from passing plain Python `-1` instead of `Rational(-1)`); fixed and re-ran cleanly.

## 2026-12-24T15:44Z–15:58Z — Prior-art, registry, and DOI/errata checks
- Checked INSPIRE-HEP citing papers: `2611.18828` (recid 3229375): 0; `2605.10635` (recid 3154267): 0; `2402.16950` (recid 2762134): 7 (none compute QCD `C(eps)`); `PoS(RADCOR2017)025` (recid 1680771): 15 (none compute Banks–Zaks `C(eps)`). (Fixed an initial `refersto:arxiv:` syntax query and retried timed-out queries by DOI.)
- Checked Crossref `filter=updates:` on all 18 cited published DOIs and all 7 DOIs of the classic background references cited via bibliography (plus `10.1016/0550-3213(92)90165-8`, not cited): all returned `total-results = 0`. (Initial unpaced batch hit HTTP 429 on 6 DOIs; retried with 3–5 s pacing and all succeeded.)
- Confirmed latest arXiv versions on `/abs/2605.10635` (`v1`) and `/abs/1707.01044` (`v2`).
- Checked preprint/result registries and web searches: `airr.science` index (only unrelated lattice-QCD/Witten–Veneziano entries), `palomar-registry.org` (0 matching entries; 2 substring hits for `9107` in `recent.json` were inside a git commit SHA), `zenodo.org` (0 hits), `aixiv.online` and `hexagonmath.org` sitemaps (0 hits), `lefttosolve.com` (0 hits), `mathpreprints.org` sitemap diff (492 URLs; 0 relevant matches, including the 2 newest entries `LSQHQ.RCZLB` and `ZSHRH.NTVLK`), and targeted web searches for headline fractions (`225/88`, `225/22`, `137/550`, `274/275`, `566293`, `820043`, `1492/46875`, `34162/421875`, `153/200`, `51/625`, `659/600`, `551/8`, `4.32263`). No prior computation of `A(eps)` or `C(eps)` in Veneziano CBZ QCD was found.
- Checked `Delta = 2` Frullani integral (caught and corrected a factor of 2 in a scratch note for `e_vac''(J)`: `pi^2 ln(|J|/mu^2) + const`, integrating to `(pi^2/2) J^2 ln(|J|/mu^2) + c J^2 = (pi^2/4) J^2 ln(J^2/mu^4) + c J^2`), and verified the exact single-flavour Ginsparg–Wilson factorization `det D_m = C(U) s^(n_0/2) prod (tilde_lambda_n^2 + s)` with `C(U)` independent of `s = m^2`.

## 2026-12-24T16:00Z–16:18Z — Standalone verifier `verify.py` development and debugging
- Built `verify.py` using only `fractions.Fraction`, SymPy 1.14.0, and `python-flint` 0.9.0 (`arb`/`acb`/`fmpq`, 120-digit precision), with AST audit confirming 0 float literals, 0 `float()` calls, 0 `assert` statements, 0 constant-integer divisions, 0 `.mid()`/`.rad()` calls, and `simultaneous=True` on every `.subs()` call.
- Added exact cross-checks against `2003.01742v3` Eqs. (A.7), (A.10), (A.11), `2605.10635v1` Eqs. (3.25)–(3.26) and all 23 monomials of Eq. (3.13), `1703.08558v1` Eqs. (3.34)–(3.37) and (4.31)–(4.34), exact finite-`N_c` `SU(N_c)` to Veneziano `O(1/N_c^2)` checks, symbolic scheme invariance through `O(eps^4)`, `Z_0` characteristic-integral check through `O(a^3)`, 4x4 Ginsparg–Wilson matrix check, Stieltjes IBP/integral checks, certified Padé root isolation, and 400-box subdivision of the 5-loop fixed-order branch.
- Four minor errors during initial `verify.py` runs, all resolved:
  1. `Li_4(1/2)` ball-radius check at `ctx.dps = 100` was slightly wider than `10^(-95)`; raised `ctx.dps` to `120` and summed 399 terms.
  2. `sp.Poly.coeff_monomial(0)` raised `ValueError`; replaced with `sp.Poly.nth(...)`.
  3. Symbolic Legendre-transform check did not simplify `(p_s - 1)` without positivity; parametrized `p_s = 1 + pm1_s` (`pm1_s > 0`) and checked `expand_log(log(ratio)) == 0`.
  4. Single coarse-box interval evaluation of `dP5/deps < 0` on `[0, 0.12] x [0, 1.2]` suffered interval wrapping; replaced with a `20 x 20` grid on `[0, 0.11] x [0, 1.2]`, monotonicity/concavity endpoint enclosures on 400 subintervals of `[0, alpha_mer_hi]`, and a `10 x 10` grid for `dP4/da > 0` on `[0, 0.2] x [1.7, 2.0]`.
- Also noted 120-digit `arb` corrected a 2-ULP cancellation drift in the earlier 15-digit exploratory `sp.N` evaluation of the `16 pi^2 A_MS` `eps^3` constant (`0.050603594997178` vs `0.0506035949971795`), and `acb_poly.roots` found the large Padé roots past `eps = 10` (`11.916526`, `18.036665`, `24.586789`) omitted by an earlier `< 10` filter.
- Full run succeeded: `exit=0`, `50.9 s`, `stderr = 0 B`, `507` lines, `24113` bytes, `ALL CHECKS PASSED (14061 verified require() calls)`.

## 2026-12-24T16:13Z–16:23Z — Live submission check and 4 clean-directory replays
- Checked live `commons_contributions.json` at `2026-12-24T16:13:55Z` (`HTTP/2 200`, `Content-Length: 17509843`, `Last-Modified: Thu, 24 Dec 2026 15:42:26 GMT`, `ETag: "6b2d3d62-10b2dd3"`, 3,698 solutions): 0 matches for `9107` or `2611.18828`.
- Read-only `gh issue list -R OpenRSI-Foundation/physics-commons --state all`: `"PC-9107"` -> 0 issues; `"PC-009107"` -> 0 issues; `"2611.18828"` -> 2 unrelated issues (`#3909` PC-183, `#6168` PC-1021; neither opened).
- Executed 4 isolated clean-directory single-threaded replays (`env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `nice -n 10`, `ulimit -v 1572864`, each directory containing only `verify.py`):
  1. `python3 -W error -I -B verify.py`: `rc=0`, `54 s`, `24113 B` stdout, `0 B` stderr, `sha256=8c4c8f585e56e510b0bfd98d3895482d14bab261c7ce93267c3183546cfaddac` (identical to `check_output.txt`).
  2. `python3 -W error -I -B -O verify.py`: `rc=0`, `48 s`, `24113 B` stdout, `0 B` stderr, `sha256=8c4c8f585e56e510b0bfd98d3895482d14bab261c7ce93267c3183546cfaddac` (identical).
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`: `rc=0`, `56 s`, `24113 B` stdout, `0 B` stderr, `sha256=8c4c8f585e56e510b0bfd98d3895482d14bab261c7ce93267c3183546cfaddac` (identical).
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`: `rc=0`, `82 s`, `24113 B` stdout, `0 B` stderr, `sha256=8c4c8f585e56e510b0bfd98d3895482d14bab261c7ce93267c3183546cfaddac` (identical).

## 2026-12-24T16:23Z–16:41Z — Drafting, LaTeX compilation, and final audits
- Drafted `proof.md`, `README.md`, `issue_draft.md`, and `log.md`. Renamed the polylogarithm constant to `\mathcal{B}_4` in `proof.md` to avoid colliding with the five-loop beta coefficient `b_4(eps)`, distinguished fixed-order loop superscripts `(\ell L)` from `eps`-order truncations `(k)`, and escaped vertical bars as `\lvert ... \rvert` inside Markdown tables.
- Re-checked live `commons_contributions.json` at `2026-12-24T16:38:42Z` (`HTTP/2 200`, `Content-Length: 17509843`, `Last-Modified: Thu, 24 Dec 2026 15:42:32 GMT`, `ETag: "6b2d3d68-10b2dd3"`; downloaded and confirmed byte-identical to the `16:13:55Z` snapshot, 0 matches for `9107` or `2611.18828`) and re-ran read-only `gh issue list -R OpenRSI-Foundation/physics-commons --state all` for `"PC-9107"` and `"PC-009107"` (0 issues each).
- Ran an exact SymPy parse-and-compare audit of the displayed series in `proof.md` (Section 4.1, Theorem 4.1(a)–(e), Proposition 4.3, and Proposition 5.1) against `check_output.txt` (47/47 exact matches, plus term-by-term verification of `b_0..b_4` against `verify.py`), audited all `>= 4`-decimal-place numbers in `proof.md` against `check_output.txt`, verified all 27 bibliography entries are cited in body prose, trimmed `issue_draft.md` `Result:` to 1,360 characters/UTF-8 bytes (3 sentences, 0 `$`), and applied minor wording/notation fixes in `proof.md` (including `mu_0^(-2 eta)` in the bare counterterm, `h in R` flow domain in Proposition 2.2(c), and `\prime` superscript formatting).
- Verified all LaTeX expressions (and non-ASCII UTF-8 characters) in `proof.md` and `README.md` with `pdflatex -interaction=nonstopmode -halt-on-error` (0 errors, 0 warnings), confirmed `verify.py` and `check_output.txt` remain byte-identical to all 4 clean-directory replays, and confirmed `issue_draft.md` formatting and release-hygiene scans pass cleanly.
