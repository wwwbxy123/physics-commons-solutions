# Work Log — PC-12229

Problem: PC-12229 (ID PC-012229), "A hierarchy of higher helicities that bounds magnetic energy"
URL: https://openrsi.foundation/openrsi-physics/#commons/p/PC-12229
Verification mode: expert (no checking program for this problem).

## 2026-12-24T00:03Z — Problem intake

- Read the authoritative problem statement and metadata for PC-12229 (`fluid_dynamics / convection-mixing-and-dynamos`, `type: construction`, `tier: research_frontier`, `evidence: E3`, `status: partially_resolved`, `checked: 2026-12-05`, no milestones). Confirmed exact match against the founding catalog entry.

## 2026-12-24T00:04Z–00:07Z — Prior-submission and collision checks

- Checked `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (HTTP 200, `content-length: 14734703`, `last-modified: Wed, 23 Dec 2026 23:13:57 GMT`, `etag: "6b2c55b5-e0d56f"`, 3,306 solutions): 0 matches for `PC-12229` or `PC-012229`; 0 matches for `higher helicit`, `borromean`, `komendarczyk`, `0906.3494`, `1309.3361`, `massey product`.
- Read-only GitHub issue searches on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-12229" OR "PC-012229"`: 0 issues.
  - `"0906.3494" OR "1309.3361" OR "2205.01143"`: 2 unrelated issues (#3766 open, #3767 closed).
  - Phrase searches matching `helicity`: 49 issues inspected by title, all unrelated (including #705, #2074, #5104, #5594, #5791).
  - `"Borromean" OR "Komendarczyk" OR "magnetic relaxation" OR "Massey product" OR "Milnor invariant"`: 4 unrelated issues (#8, #836, #867, #2074).
- Palomar registry (`trust=all`, plus `recent.json`, 649,514 bytes): 0 entries for `helicity`, `higher helicity`, `helicity magnetic`, `Massey helicity`, `Milnor helicity`, `Borromean energy`, `Komendarczyk`, `Khesin helicity`; 0 matches in `recent.json`.
- LeftToSolve API: `helicity` (4), `Borromean` (3), `Komendarczyk` (0), `Massey` (22), `Milnor` (30); all entries inspected (remaining tail of `Massey` and `Milnor` inspected at 2026-12-24T00:41Z), all unrelated.
- AIRR index (2,942 entries): 1 unrelated match (`ARR-2026-6CP940BKE88ET8R2`, Lindblad semigroups).
- `mathpreprints.org`: live `sitemap.xml` had 426 entries; 42 keyword hits in the indexed listing and the 6 newest pages (`DTJMF.RSSJK`, `FGCCZ.WNDZQ`, `MZHBT.JWKZG`, `QHGFB.WGTCC`, `WLWHW.CSJJW`, `ZQKPK.GLXHJ`) were inspected, all unrelated.
- Hexagon (`hexagonmath.org`) and aiXiv (`aixiv.online`): checked `robots.txt` (both disallow `/search`, which was not fetched), sitemaps (numeric IDs, 0 slug matches), and domain-scoped web searches (0 relevant matches; 9 Hexagon and top 10/30 aiXiv `helicity` hits from prior indexing were all unrelated).
- Zenodo API (initial request with page size > 25 returned HTTP 400; retried with `size=25`, HTTP 200): 21, 2, 0, and 2 hits across four `AND` queries, all unrelated (inspected descriptions of records 24950840, 24432949, 25547493).
- Semantic Scholar: 22 citing papers of `ARXIV:2205.01143` inspected, none resolving PC-12229 (`2506.13251` is higher-dimensional MHD; `2610.03926`, `2608.11547`, `2607.17943` abstracts unrelated; DOI `10.1007/s40818-025-00231-1` is stochastic resistive MHD relaxation). Citer requests for `0906.3494`, `1309.3361`, and `1604.03870` returned HTTP 429 and were covered via arXiv searches, Crossref, and web searches.
- arXiv searches: `helicity Massey` (2), `helicity Milnor` (4), `helicity Brunnian` (0), author `Komendarczyk` (27), `"higher helicity" OR "higher helicities" OR "higher-order helicity"` (28), `Akhmetiev helicity` (3), `"asymptotic linking" helicity` (3), `helicity "volume-preserving" OR helicity "SDiff"` (3), `helicity Peralta-Salas` (9), `helicity Khesin` (6), `helicity Cieliebak` (1), `"asymptotic crossing number"` (0), plus top 25 of broader magnetic-relaxation and magnetic-energy queries. No prior resolution found.

## 2026-12-24T00:08Z–00:43Z — Primary sources and Crossref update checks

- Opened and inspected:
  - Arnold and Khesin (1998), Ch. III PDF (`3lin.pdf`, pp. 127–205), DOI `10.1007/b97593` (Crossref `filter=updates:` 0). Note: an initial wrong DOI lookup (`10.1007/978-1-4612-0617-0`) returned an unrelated book and was discarded; verified `10.1007/b97593` via Crossref title/author query.
  - Khesin, Misiołek, and Shnirelman, `arXiv:2205.01143v2` (TeX source; Section 12, Problem 34, verified by counting uncommented `problem` environments), DOI `10.1007/s00205-023-01848-x` (updates: 0).
  - Khesin, Peralta-Salas, and Yang (2022), publisher offprint PDF (`helicityTAMS.pdf`, Trans. AMS 375(2), 909–924; `arXiv:2003.06008`), DOI `10.1090/tran/8483` (initial HTTP 429; retried at 2026-12-24T00:41Z, HTTP 200, updates: 0).
  - Komendarczyk (2009), `arXiv:0808.1533v3` (TeX source, Sections 7–8), DOI `10.1007/s00220-009-0896-z` (updates: 0).
  - Komendarczyk (2010), `arXiv:0906.3494v2` (TeX source, Def. 2.1, Thms. 2.2 and 2.8, Section 3), DOI `10.1063/1.3516611` (updates: 0; an initial wrong DOI lookup `10.1063/1.3520521` was discarded).
  - Komendarczyk and Volić (2016), `arXiv:1309.3361v2` (TeX source, Thms. A–C and proof of Thm. C), DOI `10.1017/etds.2014.83` (updates: 0). Not used as a load-bearing dependency (a step in the proof of Thm. C writes `a_i = b_i^2` when pushing forward along the diagonal).
  - Komendarczyk and Michaelides (2019), `arXiv:1604.03870v3` (TeX source, Thm. A and intro), DOI `10.2140/agt.2019.19.3335` (updates: 0).
  - Komendarczyk, Koytcheff, and Manin (2025), `arXiv:2509.02883v1` (unrefereed preprint, TeX source, Sections 1, 2, 4, 6). Cited strictly as related context (not load-bearing); all formulas and estimates in `proof.md` are proved from scratch.
  - Kudryavtseva (2016), `arXiv:1511.03746` (TeX source, title/abstract, cp1251-encoded), DOI `10.1134/S0001434616030366` (updates: 0).
  - Cardona, Chaidez, and Torres de Lizaur (2025), `arXiv:2510.12606v2` (unrefereed preprint, TeX source intro).
  - Komendarczyk, `arXiv:2001.04616v5` (TeX source intro), DOI `10.1112/blms.12575` (updates: 0).
  - Abstracts also checked: `1103.3518`, `1207.1793`, `1401.5516`, `1503.05306`, `1602.04745` (DOI `10.1073/pnas.1516213113`, updates: 0), `1812.03319`, `2003.06008`, `2506.13251`, `2607.17943`, `2608.11547`, `2610.03926`, `2611.35559`; `1105.5876` and `physics/0203048` scanned.
  - Freedman and He (1991, DOI `10.2307/2944336`, updates: 0) and Laurence and Stredulinsky (2000, DOIs `10.1016/s0764-4442(00)01598-6` and `10.1063/1.533299`, updates: 0) could not be opened in full text (zbMATH API returned HTTP 500 / timeout); neither is used as a load-bearing reference.

## 2026-12-24T00:20Z–00:45Z — Proof exploration and rejected approaches

- Tested raw `d`-linear Milnor–Massey bound `|M_{1...d}| <= C ||B||_{L^2}^d`: falsified for all `d >= 3` by winding the `d`-th tube as an iterated commutator of `n`-fold meridians (`n = m^2`, even `m >= 2`) with flux `1/n` and `||B||_{L^infty} = O_d(1)`, giving `|M_{1...d}| = n^{d-2} -> infinity`. Equal-flux `(n, 1)`-cabling of all `d - 1` remaining tubes gives `|mu_{1...d}| = n^{2(d-1)}` with `Phi_i = 1/n`, proving homogeneity degree `2(d - 1)` is sharp (Theorem A).
- Rejected bounding `|lk(K_d, K_d')|` via Arnold's helicity inequality (only gives `O(n^2)`, too weak for `L^infty` twist control) or average crossing number (same `O(n^2)` at unit-thickness scale). Replaced by an explicit once-punctured-torus Seifert surface inside a fixed handlebody template mapped through zero-framed `(n, 1)`-handles (built from a smoothed comb Hamiltonian cycle on the `m x m` grid), giving exact `lk = 0` for `K_d^{(n)}` and exact `lk = n - 1` before untwisting for each `(n, 1)`-handle.
- Rejected uniform fiberwise-primitive bounds for arbitrary non-periodic `B` tangent to `partial T_k` (`d >= 3`): a `(p, 1)`-cable of flux `1/p` has net flux `1` and bounded `int |df ^ xi|`, while primitive oscillation can grow like `p`. Restricted the `d >= 3` hierarchy to periodic-orbit flux tubes (while keeping arbitrary `B`-invariant solid tori for `d = 2`).
- Rejected iterative pruning of `xi_k` using `omega_{a,b}` (circular, since pruning `xi_k` alters `omega_{a,b}`). Replaced by a positive Riesz-potential majorant `R` (explicit Biot–Savart on `R^3`, Levi parametrix for `d^* G` on closed 3-manifolds) and a single-shot Markov pruning prior to constructing the `U_d(R)`-connection (Theorem C).
- Rejected absorbing the `A_1 ^ A_2 ^ A_3` term via `Phi_min <= C ||B||_{L^2}` (false for a single spinning hollow cylinder). Replaced by discreteness/rationality `|mu_{1...d}| >= q^{-(2d-3)}` when nonzero (`q = 1` for ball-contained links), forcing `S >= s_0 > 0` and absorbing `1 + S` into `S`.
- Noted that for `Sigma_g x S^1` (`g >= 2`), the universal cover `H^2 x R` only immerses conformally into `R^3`, whereas the intermediate cover `H^2 x S^1` embeds conformally onto `R^3 \ {z-axis}`; used `H^2 x S^1`.
- Deferred untruncated `d >= 4` bounds on arbitrary 3-manifolds outside the `b_1 <= 1` / conformal-covering class (e.g. `Nil`, `Sol # T^3`) as an explicit open question; proved untruncated `d = 2` and `d = 3` (via symmetric trilinear `I` and triple cup product) plus a saturated `Phi_min^2` hierarchy for all `d >= 2` on all compact connected oriented 3-manifolds via a geodesic-ball dichotomy and multi-tube `R`-algebra (Theorem D).
- Designed a self-contained extension of Khesin–Peralta-Salas–Yang (2022) to any `SDiff_0`-invariant open subset of `{H_1 = c} \ {0}` on compact connected oriented 3-manifolds with or without boundary (Theorem B).

## 2026-12-24T00:46Z–01:02Z — Exact-arithmetic verification script

- Wrote standalone `verify.py` using only Python standard-library `int` and `fractions.Fraction` (no `math`, no floats, no `assert` statements; strict `require()` checking `type(cond) is bool`).
- Initial run (Python 3.13.18, `-W error -I -B`): 19,282 exact `require()` checks passed on the first run.
  - Confirmed Borromean rings `(\sigma_1 \sigma_2^{-1})^3`: `mu_123 = -1`, `mu_132 = 1`, all 6 pairwise linking numbers 0, cyclic symmetry holds.
  - Confirmed Whitehead link `\sigma_1 \sigma_2^{-1} \sigma_1 \sigma_2^{-2}`: 2 components, writhes `(-1, 0)`, `lk = 0`; zero-framed 6-braid 2-cable has all 12 ordered pairs 0, all 24 ordered triples 0, `mu(1a, 1b, 2a, 2b) = -1`, `mu(1a, 2a, 1b, 2b) = 2`, cyclic symmetry across all 24 quadruples.
  - Confirmed exact 3-braid elimination of Whitehead longitude `l_2 = [b, a][b, a^{-1}]` (and Borromean `l_3 = b^{-1} a^{-1} b a`).
  - Confirmed Euclidean Riesz-potential constant `C_1 = 5` (via `69984 / 9 = 7776 < 5^6`), majorant recursion constants `m_1 = 40` (`d = 2`), `m_2 = 23200` (`d = 3`, `C'_3 <= 50267`), `m_3 = 41468000` (`d = 4`), `m_4 = 161285300000` (`d = 5`), coefficientwise polynomial domination for `d = 2..5`, and `d = 6..8` recursion values.

## 2026-12-24T01:02Z–01:19Z — Proof drafting, self-audit, and clean-directory replays

- Drafted `proof.md` (Sections 1–7) and performed a line-by-line self-audit. Corrections made during drafting/audit:
  - Fixed a sign typo (`-P(...)` to `+P(...)`) in the homotopy ODE of Lemma 2.1(2) and "enlarge" to "shrink" for the concentric-core parameter `epsilon` in Proposition 2.4(2).
  - Clarified support/cutoff margin (`N^{-2}` vs `2 N^{-2}`) and the `w_alpha = 0` case in Lemma 2.9.
  - Tightened the `T_i`–`C_i` separation proof to `>= 1/8` (accounting for `|x - 10i| <= 1/16`), replaced `h` by `rho_0` in `C_0` in Lemma 3.2(2), and added the explicit `1/4`-similarity ball check `2 + 11/16 < 11/4` for `T_i^{(n)}`.
  - Generalized Proposition 3.4(3) (Whitehead link) to arbitrary nonnegative `eta_i` of integral 1 (allowing strictly two connected support components, e.g. `f_0 = 1/3` giving `H_4 >= 2/729`, `H_4^{sat} >= 2/27`) and added the explicit 6-crossing Borromean trace in Proposition 3.4(2).
  - In Lemma 4.2(2), required no extra zeros in the closure `overline{O}`; in Lemma 4.3, renamed local Hamiltonians `h_1, h_2` and the omega-limit point `x_*` to avoid symbol clashes, and bounded `|epsilon_2| < rho_* / (2k)`.
  - In Lemma 5.2, corrected the dyadic-annulus lower bound from `d(y, z) >= (1/2) d(x, y)` to `d(y, z) >= (1/4) d(x, y)` (for `r < d(x, y) <= 2r`).
  - In Section 6.1, corrected the distributional test form for `d(tilde beta_k) = 0` from a 1-form to a 0-form `phi in C^infty_c(S^1 x R^2)`.
  - In Section 6.2, separated the nonzero triple-cup-product case (`m >= 3`, `V^perp != {0}`) so the maximum over `1 <= p < q <= m` is nonempty, and noted `m_Q > 0` in Section 6.3.
  - Corrected the title of [KV16] from "of links" to "of knots" after checking line 126 of the `arXiv:1309.3361v2` TeX source.
- Added 8 corresponding exact checks to `verify.py` (Whitehead `l_2`, Borromean `l_3`, `1/8` gap, ball-containment, `576`, `2/729`, `2/27`), bringing the total to 19,290 exact `require()` checks.
- Ran four clean-directory replays of `verify.py` on Python 3.13.18 (`-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`). All four exited 0 and were byte-identical (`sha256: 251d126e91fb6985887bac6d81a8ef8e8f690791255192b7299ecd3c70e06d7f`), saved as `check_output.txt`.
- Final collision re-check at 2026-12-24T01:19:19Z–01:21:38Z: read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search '"PC-12229" OR "PC-012229"'` returned `[]` (0 issues). Initial HEAD on `commons_contributions.json` returned `14734703` bytes (`etag: "6b2c55b1-e0d56f"`); a fresh GET at 2026-12-24T01:20:51Z captured the newly updated file (`14908764` bytes, `last-modified: Thu, 24 Dec 2026 01:19:18 GMT`, `etag: "6b2c7316-e37d5c"`, 3,319 solutions): 0 matches for `PC-12229` or `PC-012229`, and 0 matches for `higher helicit`, `borromean`, `komendarczyk`, `0906.3494`, `1309.3361`, `massey product`, `brunnian`.
- Verified Crossref bibliographic metadata (volume, issue, pages/article number, title) for the 7 remaining journal DOIs cited in `proof.md` (in addition to `10.1090/tran/8483` and book DOI `10.1007/b97593` checked earlier); updated `[KM19]` to include `no. 7` and `[Kud16]` from `no. 4` to `no. 3–4` in `proof.md` and `issue_draft.md`.

## 2026-12-25T00:09Z–00:27Z — Revision for issue 6231 (Freedman–He comparison and scope calibration)

- In response to the review on issue 6231, inspected [AK98] (1998, 1st ed.) Chapter III PDF (`3lin.pdf`) §5 (pp. 162–170; visually checked pp. 163–167 and 169–170: Theorem 5.3, eq. (5.3), Remarks 5.4(A) eq. (5.4) and 5.4(C), Theorem 5.9, Corollaries 5.10–5.11, Theorem 5.12, Definition 5.13, Remark 5.14, Lemma 5.15, and the normalization `E_2 = 2 E_g`) and §7.C (pp. 185–188: Definition 7.14, Remarks 7.16–7.18), plus [KM19] (`arXiv:1604.03870v3`) §§1 and 5 (Theorem A and average crossing-number proof), [Kom09] (`arXiv:0808.1533v3`) §§5–6 (ergodic/flux statements) and §§7–8, and [KKM25] (`arXiv:2509.02883v1`) §1.
- Checked `https://annals.math.princeton.edu/1991/134-1/p06` for Freedman and He (1991): links only to JSTOR (no open PDF), so kept as an unopened classical reference (not listed under `Sources used:` or Section 7, and not used as a premise), alongside Laurence and Stredulinsky (2000) and Arnold and Khesin (2021, 2nd ed.).
- Verified Crossref metadata and `filter=updates:` (all `total-results = 0`) for `10.2307/2944336`, `10.1007/b97593`, `10.1007/978-3-030-74278-2`, `10.1016/s0764-4442(00)01598-6`, `10.1063/1.533299`, and `10.1090/tran/8483`, and re-checked Crossref published titles/metadata for the cited journal DOIs; aligned `[KM19]`, `[KV16]`, `[Kud16]`, `[Kom09]`, and `[Kom10]` titles and explicit arXiv versions (`1602.04745v1`, `1511.03746v2`, `2003.06008v1`), added `1st ed.` on `[AK98]`, and marked unrefereed preprints and context-only sources as never used as premises.
- Updated `proof.md` (Sections 1.2–1.4, 3.2 heading, and 7), `README.md`, and `issue_draft.md`: added an explicit comparison with the Freedman–He nonsplit flux-tube link bounds (stating where Freedman–He is stronger in `R^3`, what Theorems C, D, and Corollary E add in Milnor-invariant growth, ambient manifolds, and a metric-independent graded Milnor–Massey hierarchy, and noting `[KM19]` Theorem A and §5), added a per-result prior-art status table in `proof.md` Section 1.4 covering all 12 theorems, propositions, and corollaries (summarized in `issue_draft.md` `Notes:`), adjusted headline claims from "sharp" to "sharp-exponent" (clarifying numerical constants `C_d` are not sharp and `(1/2)(pi/16)^{1/3} < 5*2^{-4/3}` at `d = 2`), restricted the Brunnian separation wording to Theorem A's families and periodic-orbit tubes, clarified `H^1 = H^2_c = 0` in Section 1.2 to match Section 2.3, and backticked inline math expressions containing `*` or `_` in `issue_draft.md`.
- Kept `verify.py` and `check_output.txt` byte-identical to the prior submission (`verify.py` sha256 `5388ca9c49f3a7f7a889979ea19f0f9f5b1fa4ac1cc64447e126ca508f50202c`, `check_output.txt` sha256 `251d126e91fb6985887bac6d81a8ef8e8f690791255192b7299ecd3c70e06d7f`). Re-ran a clean-directory single-threaded replay (`env -i`, Python 3.13.18, `-W error -I -B -O`) at 2026-12-25T00:16:52Z–00:16:54Z: exit 0, 1,425 bytes stdout (byte-identical to `check_output.txt`), 0 bytes stderr.
