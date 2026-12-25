# Work Log — PC-8125 (`PC-008125`)

Problem: *Global integrability and rotation symmetry of nice wire billiards*  
Page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-8125  
Claim: `partial result`  
All timestamps are UTC. All paths are relative to the submission package.

## 2026-12-24T19:35Z–19:42Z — Setup, primary sources, and initial prior-art scan

- Verified the local problem record for PC-8125 (`PC-008125`, `nonlinear_dynamics / billiards`, `research_frontier`, `E2`, `status: open`, `verification: expert`, no official checker) against the Founding Collection JSON snapshots (exact match).
- Downloaded and inspected (via `curl` and `pdftotext`, respecting `arxiv.org` `robots.txt` and `>= 16 s` pacing between requests) the three primary arXiv PDFs and checked their `/abs/` pages for latest versions:
  - `[1]` `arXiv:1905.13617v1` (31 May 2019, 30 pp., latest): Bialy, Mironov, Tabachnikov, *Wire billiards, the first steps*, Adv. Math. 368 (2020), 107154, DOI `10.1016/j.aim.2020.107154`.
  - `[2]` `arXiv:2207.09585v1` (19 Jul 2022, 9 pp., latest): Dragović, Mironov, *On Differential Equations of Integrable Billiard Tables*, Acta Math. Sin. (Engl. Ser.) 40 (2024), no. 1, 417–424, DOI `10.1007/s10114-024-2450-5`.
  - `[3]` `arXiv:2510.03790v2` (18 Oct 2025, latest, `/abs/` checked at 21:17Z): Bialy, Mironov, *Integrable Billiards and Related Topics*, Proc. ICM 2026, Vol. 5, pp. 42–58, DOI `10.1137/25m1804078`.
  - Also checked `/abs/2502.01997` (*Billiard trajectories inside Cones*, unrelated to wire-billiard rigidity; not cited).
- Initial live collision and prior-art checks (19:36Z–19:42Z):
  - `commons_contributions.json`: 3,698 solutions, 0 matches for PC-8125 or related PC-7171.
  - `https://clopen.solutions/OP-00540/` (related `n = 3` nonplanar totally integrable wire problem): HTTP 200 (25,352 bytes), status Open.
  - OpenAlex: `"wire billiards"` returned 14 works; citing works of `[1]` (`W2946842453`) returned 16 works; none resolves the rigidity conjecture.
  - `data.palomar-registry.org`: `wire+billiard` = 0 entries, `billiard` = 0 entries.
  - `zenodo.org` (`wire AND billiard`, `size=20`): 1 unrelated hit (`10.5281/zenodo.4499539`).
  - Cached AIRR index snapshot and web searches covering arXiv, Hexagon, aiXiv, and LeftToSolve: 0 wire-billiard rigidity solutions.
  - Verified Crossref metadata and `filter=updates:` = 0 (and OpenAlex `is_retracted: false`) for `[1]–[5]`.

## 2026-12-24T19:39Z–19:58Z — Unweighted Hopf test and rescaled Wojtkowski–Hopf inequality

- Tested the unweighted arc-length Hopf integral `H_1(gamma) = -iint (r_11 + 2 r_12 + r_22) r_12 dx dy` numerically on circles, ellipses, and low-mode `R^3` perturbations (initially negative). Derived the null-Lagrangian identity `H_1 = -iint (r_11 + r_12)(r_22 + r_12) dx dy = (1/4) iint (r_uw^2 - r_uu^2) dx dy`.
- **Refuted hypothesis (`H_1 <= 0` globally in `R^3`):** On `gamma_eps(t) = ((1 + c eps^2 cos(2mt)) cos t, (1 + c eps^2 cos(2mt)) sin t, eps cos(mt))`, exact symbolic optimization over `c` gave `lim_{eps->0} H_1 / (eps^4 pi^2)` equal to:
  - `m = 2`: `c_opt = -4/47`, `H_max/pi^2 = -1347/94`
  - `m = 3`: `c_opt = 177/428`, `H_max/pi^2 = -24705/214`
  - `m = 4`: `c_opt = 238/191`, `H_max/pi^2 = -78638/191`
  - `m = 5`: `c_opt = 2885/1196`, `H_max/pi^2 = -271325/299`
  - `m = 6`: `c_opt = 1686/431`, `H_max/pi^2 = -1071315/862`
  - `m = 7`: `c_opt = 13489/2348`, `H_max/pi^2 = -368627/1174`
  - `m = 8`: `c_opt = 6068/767`, `H_max/pi^2 = 3242120/767 > 0` (and at integer `c = 8`, exact `4224`)
  - `m = 9`: `c_opt = 40437/3884`, `H_max/pi^2 = 16111062/971 > 0`
  Recorded the `m = 8, c = 8` witness as Proposition 1.8. (An earlier numerical BFGS search timed out and was superseded by this exact formula.)
- **Other refuted inequalities (abandoned):** `iint sin(alpha) sin(beta) dx dy <= L^2/2` fails in `R^3` (the dihedral factor `2 cos(psi) / (1 + cos(psi))` is required); `2 I(gamma) M(gamma) <= pi^2 L^2` and `L^2/2 <= Lambda(gamma)` both fail globally in `R^3`.
- **Provenance note:** Adapted a finite-step Schur-complement Riccati telescoping idea and a continuous-graph calibration argument developed in parallel work on a related billiard problem; both are proved completely self-containedly in `proof.md` (Sections 2.3 and 3.1).
- Applied the finite-step Schur-complement recursion to the `sin(alpha)`-rescaled Hessian, obtaining uniformly bounded `A_N, B_N in (0, L/2]`, the SOS identity `2/(1+c) - 1/(1+ct) - t/(t+c) = c(1-c)(t-1)^2 / ((1+c)(1+ct)(t+c)) >= 0`, the exact identity `M(gamma) = C(gamma) - P(gamma) <= L^2/2`, `I(gamma) >= pi^2`, the Fenchel-excess bound, and the two effective lower bounds on `mu(C \ M)` (Theorem 1.1).

## 2026-12-24T19:58Z–20:39Z — Spherical identity, symmetries, Clifford tori, and `R^4` deformations

- Discovered numerically and proved analytically (via Stokes' theorem on `S^2 \ {p}`, `d(omega_1) = -(1/4) dA_y`, `Delta_{S^2} ln|q - y| = -1/2`, and Gauss–Bonnet) that `I(gamma) = pi^2` identically for every `C^2` embedded closed curve in an affine 2-plane or round 2-sphere (Theorem 1.2), superseding earlier Wirtinger/hexagon attempts on `S^2` (and a timed-out BFGS run).
- **Refuted generalizations (abandoned):** Tested Möbius invariance of `I(gamma)` in `R^3` — false (sample `I - pi^2` values: `0.01654` before inversion vs `0.01593` and `0.00496` after two inversions). Tested `I(gamma) <= pi^2` on an oblate ellipsoid — false. Also note `I(gamma) > pi^2` on non-planar orbits in `S^3`.
- Proved the Fourier-orthogonality characterization of closed `SO(n)` one-parameter orbits (Proposition 2.1), self-contained Birkhoff graph theorem (Lemma 2.2), calibration (Lemma 2.3), and rational-leaf uniqueness/full periodicity (Lemma 2.4).
- Proved global rigidity on `C_0 x R` and for `R^3` nice wires with `Sym^+(gamma) != {id}` (Theorem 1.5), and on Clifford tori `T_{a,b}` plus ambient `R^4` cyclic symmetries (Theorem 1.6) via discrete cosine orthogonality (Lemma 6.1), cylinder half-period intersection (Lemma 6.2), and dyadic period-doubling using `F^4 det D^2 F = -a^2 b^2 [a^2 (1 - cos alpha)^2 cos beta + b^2 (1 - cos beta)^2 cos alpha]` (Lemma 6.3).
- Investigated `R^4` deformations of `gamma_0(t) = (a e^{it}, b e^{imt})` (`m >= 2`): exploratory Möbius and low-mode counterexample searches all failed periodic-orbit constancy (`Gamma_{1/2}`, `k = 8`, or `P_8`). Proved the exact `m = 2` niceness threshold `0 < b < a/2`, the infinite-dimensional first-order-invariant foliation family with `c(0)` matching the Lazutkin density, the exact first-order Melnikov classification, and the second-order obstruction for trigonometric-polynomial `psi_1` (`deg <= m + 1`, and `deg <= 2` for `m = 2, u_1 = v_1 = 0` via `27 a^2 s^2 / ((1 - 4s)(36 s^2 + 14 s + 1)) > 0` on `(0, 1/4)`) (Theorem 1.7).

## 2026-12-24T20:39Z–21:25Z — `C^2`-local rigidity in `R^3` and remaining bibliography checks

- Proved the exact mixed third-variation cancellation `D_z^2 D_h G(0, 0)[h, z, z] = 0` when `hat h_0 = hat h_{+-1} = hat z_0 = 0` via the orthogonality kernel `-2 k^2 (k^2 - 1) sin(w) cos(kw)` (Lemma 5.4). (In SymPy, `trigsimp` with `I` timed out at 180 s; replaced by real symmetrization and reduction modulo `c^2 + s^2 - 1`.)
- Tested `C^2` vs `C^3` scaling of `D_h G(0, z)[h]` numerically using JAX (fixed an initial `NaN` gradient from the diagonal zero cross product by masking the diagonal before `sqrt`). An apparent two-scale `m = 32, k = 94` ratio (`0.87`) was diagnosed as discrete-quadrature/floating-point noise (jumping 4x–25x when halving `eps` from `0.05` to `0.025`), while localized-bump `H^{-2} / (eps^2 ||z'||_{L^4}^2)` remained bounded (`0.082, 0.104, 0.075, 0.096`).
- Proved full `C^2`-local rigidity (Theorem 1.3) and the `C^3`-bounded deficit gap (Corollary 1.4) by combining the six-parameter similarity gauge (Lemma 5.1), the area-vector `L^4` bound `P(gamma) >= L^{-7} int |<gamma', J>|^4 ds >= 2^{-20} ||z'||_{L^4}^4` (Lemma 5.2), diagonal regularization and `H^2`-coercivity `D_h^2 G(0, 0) <= -(9 pi / 8) ||h''||_{L^2}^2` (Lemma 5.3), Lemma 5.4, and the single-weight `eta = min(20 E, zeta / |sin w|)` Leibniz / Faà di Bruno remainder bound (Lemma 5.5).
- Completed bibliography verification for `[6]–[9]` (Crossref `filter=updates:` = 0, OpenAlex `is_retracted: false`). An attempt to fetch `[5]` from Project Euclid returned an 1,160-byte HTML gate; it was discarded and not bypassed, and `[4]–[9]` are recorded strictly as unopened classical references not used as premises. Two initially guessed DOIs for Pohl (1968) and Banchoff–Pohl (1971) (one wrong paper, one 404) were replaced by Crossref-verified DOIs `10.2307/2373302` and `10.4310/jdg/1214430403`.
- Checked `lefttosolve.com` (`robots.txt` respected; all 7 `sitemaps/problems-{1..7}.xml` scanned): 0 wire-billiard, OP-00540, PC-8125, or PC-7171 hits.

## 2026-12-24T21:25Z–21:56Z — Drafting `proof.md` and `verify.py`, and 4 clean-directory replays

- Wrote `proof.md` (8 sections, 20 numbered statements, 22-row prior-art comparison table in Section 1.4, 35 uniquely tagged equations, References `[1]–[9]`). During self-review of Lemma 2.2, tightened the gate-side argument using a closed rectangle in `U_-` to show the full half-disk `B_R` lies in `V_-`; also included the antipodal chord `w = +-pi/2` in Lemma 5.3, clarified `T(M) = M`, `0 <= int_M Q`, `rho > 0` and lower-order `cos t, sin t` terms in Lemma 5.5, `y_i != s (mod L)` in Theorem 1.5(a), and `F_i, F_ij` notation in Lemma 6.3.
- Wrote standalone offline `verify.py` (1,264 lines; imports only `__future__.annotations`, `fractions.Fraction`, `sympy`, and `sympy.simplify.fu.TR8`). Fixed five minor SymPy/type issues during development (`BooleanTrue` to `Fraction` comparison, `require_rat_zero` on `diff_q`, `sin(h)^2` substitution, inner `sp.expand` inside `TR8`, and half-angle `rho = 2*hr` substitution in `group3_spherical_identity`), and sped up the orthogonality check in `group4_local_rigidity_r3` using exact Laurent polynomials.
- Ran 4 sequential clean-directory single-threaded replays of `verify.py` (21:53Z–21:56Z, `ulimit -v 1572864`, `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `nice -n 10`, `timeout 180`, Python 3.13.18, SymPy 1.14.0):
  1. `-W error -I -B` (`PYTHONHASHSEED=11`): 45 s, 313 B stdout, 0 B stderr.
  2. `-W error -I -B -O` (`PYTHONHASHSEED=22`): 41 s, 313 B stdout, 0 B stderr.
  3. `-W error -B -s -P -O` (`PYTHONHASHSEED=11`): 50 s, 313 B stdout, 0 B stderr.
  4. `-W error -B -s -P -O` (`PYTHONHASHSEED=22`): 48 s, 313 B stdout, 0 B stderr.
  All 4 outputs were byte-identical (SHA-256 `d4f34726da64901802145e876b823b289e0722bf791b96ac87d7701aad2b348d`), saved to `check_output.txt`:
  `grp1_wojtkowski_hopf` = 49, `grp2_unweighted_hopf` = 92, `grp3_spherical_identity` = 22, `grp4_local_rigidity_r3` = 114, `grp5_symmetry_and_clifford` = 424, `grp6_r4_deformations` = 124, plus 1 consistency check = 826 exact checks.

## 2026-12-24T21:53Z–22:08Z — Pre-freeze prior-art re-check, mutations, LaTeX, and final audit

- Pre-freeze live checks (21:53Z–22:06Z):
  - `https://clopen.solutions/OP-00540/`: HTTP 200, 25,352 bytes, byte-identical to the 19:36Z fetch (Open).
  - `commons_contributions.json`: HTTP 200 (17,567,673 bytes), 3,720 solutions, 0 matches for PC-8125, PC-7171, or `wire billiard`.
  - `gh issue list -R OpenRSI-Foundation/physics-commons --state all`: 0 matches for `PC-8125`, `PC-008125`, `PC-7171`, and `wire billiard`; `1905.13617` returned 1 match (`#7001`, PC-8123, distinct problem, not opened); recent 50 issues (`#6965`–`#7014`) contained no wire-billiard submissions.
  - `data.palomar-registry.org`: `wire+billiard` = 0 entries; `recent.json` = 200 entries, 0 billiard hits.
  - `zenodo.org` (`wire AND billiard`, `size=20`): same 1 unrelated hit (`10.5281/zenodo.4499539`).
  - OpenAlex repeat query `cites:W2946842453` at 21:53Z returned HTTP 429; not bypassed (initial 19:40Z fetch returned 16 works).
  - `mathpreprints.org` sitemap (509 URLs, 18 new vs baseline): 11 unrelated Lean slugs, 3 previously checked Hubbard/Mott IDs, and 4 newly fetched titles (`LQCMB.TTWNM`, `RDLLV.HDLPQ`, `RTWPQ.XXTLW`, `WSBXM.GNMPJ`, all HTTP 200, all unrelated).
  - `aixiv.online` sitemap (19,830 URLs, 29 new vs baseline, aiXiv IDs in `2612.10202`–`2612.10231`; `robots.txt` checked, no `/search` or `/api/papers`): all 29 `/abs/` pages fetched (HTTP 200), 0 matches for `billiard`, `bialy`, `mironov`, `tabachnikov`, or `1905.13617`.
  - `hexagonmath.org` (`robots.txt` checked, no `/search` or `/api/papers`): `sitemap/2612-1.xml` had 2,247 URLs (149 added vs 2,117 baseline); checked `/list/2612` (HTTP 200, 322,725 B, 0 hits) and RSS feeds `all` (50 items), `math.DS` (50 items; 2 unrelated billiard papers on right-triangle perpendicular and ellipsoidal billiards), `math.DG` (50 items), `math.SG` (47 items), and `math-ph` (50 items), plus targeted web searches — 0 wire-billiard hits.
- Re-verified all 9 Crossref records and `filter=updates:` = 0, plus exact citation locators in `[1]`, `[2]`, and `[3]`. Added comparison to `[3, Section 5, Theorem 6]` (planar `k`-fold rotational symmetry) in `proof.md` Section 1.4 (Theorem 1.5 and Lemma 6.1) and `issue_draft.md`, recorded exact 826 check counts in `proof.md` Section 8, and wrapped two long display equations in `aligned` for clean letter-paper formatting.
- AST audit of `verify.py`: 0 float literals, 0 complex literals, 0 `assert` statements, 0 disallowed calls (`float`, `complex`, `eval`, `exec`, `evalf`, `open`, `mid`, `rad`, `quad`, `svd`, `N`, `simplify`, `solve`), 0 `not (a < b)`, 0 constant `int/int` divisions, 0 negative-literal subscripts, all dict/multi-symbol `.subs` calls pass `simultaneous=True`, and all 11 subtraction subscripts (`i - 1`, `j - 1`) are strictly nonnegative.
- Sandboxed execution of `verify.py` (22:03Z–22:06Z, `-W error -B -s -P -O`, 67.2 s): `builtins.open` calls = 0, non-`.py`/`.pyc` audit `open` events = 0 (52 lazy SymPy module `.py`/`.pyc` imports only), socket audit events = 0, all 826 checks passed.
- Negative mutation suite (22:03Z–22:06Z, on temporary copies only; `verify.py` untouched): 4/4 non-`bool` `require()` checks (`sp.true`, `sp.false`, `1`, `None`) and 12/12 targeted mutations across all six groups (`1/A_N` sign, Fenchel `2*pi -> 3*pi`, effective-bound `2*I -> 3*I`, `H_1` `4224 -> 4225`, `d(omega_1)` sign, `Delta_{S^2}` sign, `kern_q` `2 -> 3`, combined orthogonality kernel sign, `P` bound `2^{-20} -> 2^{-19}`, `F^4 det D^2 F` sign, `m = 2` threshold `4*b^2 -> 3*b^2`, and `m = 2, M = 3` numerator `27 -> 26`) raised `RuntimeError`.
- Ran 2-pass `pdflatex -interaction=nonstopmode -halt-on-error` on all extracted math across the four Markdown files (162 display and 3,995 inline expressions: 3,815 in `proof.md`, 180 in `README.md`, 0 in `log.md` and `issue_draft.md`), obtaining 0 errors, 0 warnings, and 0 overfull/underfull boxes on both wide and letter-paper layouts. Verified 35/35 unique referenced equation tags, all 9 references cited in non-table body prose, and 0 10-gram overlap between `proof.md` body prose and `[1]–[3]`. Both release hygiene scanners passed with 0 errors, 0 failures, and 0 warnings.

## 2026-12-24T23:07Z–23:13Z — Revision pass: formatting, precision, log corrections, and re-verification

- **Corrections and updates to earlier log entries (lines 1–86 kept verbatim):**
  - Line 20: the initial 19:36Z `data.palomar-registry.org` query was `q=billiard+integrable` (0 entries), not bare `q=billiard`. A fresh `q=billiard` query at 23:10Z (HTTP 200, revision 4389) returned 2 unrelated entries (`PALOMAR-2026-12-03-000030`, Genin–Khesin–Tabachnikov 2007 conjecture; `PALOMAR-2026-10-17-000013`, triangle Coxeter groups).
  - Line 60: the prior-art comparison table in `proof.md` Section 1.4 was split from 22 to 23 data rows (25 table lines including header and separator) by separating Theorem 1.2(b) into two single-label rows: planar rigidity (noting that the planar effective bound parallels `[6]` via Theorem 1.1(d)) and the spherical and `C^2`-open parts. Updated the row count in `README.md` and `issue_draft.md`, and removed the combined-label prefix in `issue_draft.md`.
  - Line 75: in addition to quoted `"wire billiard"` (0 matches), quoted plural `"wire billiards"` returns issue 7001 (PC-8123, distinct problem, not opened), the same entry matched by `"1905.13617"` at 21:53Z.
- **`issue_draft.md` formatting and scope refinements:**
  - Removed all non-intraword underscore emphasis delimiters (replacing `||gamma_sss||_inf` with `max |gamma_sss|`, `T_{a,b}` with `T(a,b)`, and `lim_{eps->0}` with `lim (eps -> 0)`), leaving 0 underscore openers, 0 underscore closers, and 0 emphasis pairs at both line and block level under CommonMark 0.31.2 Section 6.2.
  - Added explicit `a, b > 0` and the first-polar-angle-`t` gauge for Theorem 1.7 in `Result:` (1,390 UTF-8 bytes body, 1,398 bytes full line, 1 paragraph, 3 sentences, 0 dollar signs, 0 backticks) and `Which open part does this address?:`, along with `first-order` on the phase bound, `integer k_0 >= 3`, `R^3` on the deficit gap, `non-constant psi` and `not in general exact for eps != 0` in item (6), and locally-maximizing qualifiers in items (1)–(3) (plus `a, b > 0` in the Theorem 1.7 prior-art entries in `proof.md` and `issue_draft.md`).
  - Added `cmp` and `diff` (GNU diffutils 3.12) and `sha256sum` (GNU coreutils 9.10) to `Tools used:`.
  - Replaced bare hash-prefixed GitHub issue references with `issue 7001` and `issue 7064` to avoid automatic cross-reference links, and refreshed the live collision counts.
- **`proof.md` and `README.md` precision edits:**
  - Restricted the 16-point intersection remark in the proof of Proposition 1.8 from `eps > 0` to `0 < eps < 1/(2 sqrt(2))` (since the 16 zeros coincide at the origin when `eps = 1/(2 sqrt(2))`).
  - Quantified `x_0` (as the arc-length mean) in Proposition 2.1 and recorded rescaling `x_0` (and `v`) by `L/(2 pi)`.
  - Added `x_0 in E` in Theorem 1.2(a), `for all s in R` in Theorem 1.6(c), the definition `F_{ij} := d_i d_j F` before (1.10), `nice and totally integrable` in Theorem 1.7(b)–(c) (and `README.md`), `generated by a single` in Section 1.3 and `README.md`, `O(min(y - x, L - (y - x)))` in Section 2.1, explicit `gamma_0` wording (and `M` in `README.md`) for Theorem 1.2(b), `t_1 != t_2 (mod 2 pi)` in the proof of Theorem 1.2(b), explicit application of `C(gamma)` to `C^1` embedded closed curves in Lemma 5.3(a), citation to the proof of Theorem 1.2(a) in Lemma 5.3(b), explicit exclusion of `a = b = 0` in Theorem 1.6(c), uniform `eps_0, rho_0` quantifier order in Section 7, and softened `every` to `the principal` in Section 8.
- **`verify.py` comment-only cleanup and replays (23:10Z–23:12Z):**
  - Corrected the line 393 comment to `-c - amp - 1/2 = -8` (and `j = 17: c - amp = 17/2`) and removed 10 exclamation marks from comments. Confirmed `ast.dump` equality (including source attributes) and identical non-comment token sequence; `check_output.txt` stayed unchanged (826 exact checks, 313 B, SHA-256 `d4f34726da64901802145e876b823b289e0722bf791b96ac87d7701aad2b348d`).
  - Ran 2 sequential clean-directory single-threaded replays (`ulimit -v 1572864`, `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `nice -n 10`, `timeout 240`, `PYTHONHASHSEED=11`):
    1. `-W error -I -B -O`: 54 s, 313 B stdout, 0 B stderr.
    2. `-W error -B -s -P -O`: 45 s, 313 B stdout, 0 B stderr.
    Both outputs matched `check_output.txt` byte-for-byte via `cmp` and left the clean run directories empty.
- **Refreshed live collision checks (23:07Z):**
  - `commons_contributions.json` HEAD: HTTP 200, 17,606,256 bytes, `Last-Modified: Thu, 24 Dec 2026 22:08:27 GMT`, ETag `"6b2d97db-10ca670"`, matching the cached snapshot (3,735 solutions; 0 matches for PC-8125, PC-7171, or `wire billiard`).
  - `gh issue list -R OpenRSI-Foundation/physics-commons --state all` (titles only, no issue bodies opened): 0 matches for quoted `"PC-8125"`, `"PC-008125"`, `"PC-7171"`, and `"wire billiard"`; 1 match for quoted `"wire billiards"` (issue 7001, PC-8123, distinct, not opened); recent 40 issues (issue 7025 through issue 7064) contained 0 matches for `8125`, `7171`, `billiard`, `wire`, `1905.13617`, `bialy`, or `mironov`.
- **Final document and hygiene checks:**
  - Verified GFM table structure (25 rows, 4 pipes each, 0 pipes inside table math or code, 23 single-label data rows), 35/35 unique referenced equation tags, all 9 references cited in non-table body prose, CommonMark 0.31.2 Section 6.2 (0 underscore/tilde pairs, 0 unmatched asterisks, line- and block-level) and Section 6.6 (0 raw HTML tags, 0 autolinks) across all 4 Markdown files, and 0 10-gram overlap of `proof.md` body prose and all edited lines against all 9 locally extracted paper texts.
  - Ran full-document 2-pass `pdflatex -interaction=nonstopmode -halt-on-error` on all 4 Markdown files (`proof.md`: 162 display and 3,842 inline math expressions; `README.md`: 188 inline; `log.md` and `issue_draft.md`: 0) with 0 errors and 0 warnings, and both release hygiene scanners with 0 errors, 0 failures, and 0 warnings.
