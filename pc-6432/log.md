# Work Log — PC-6432 (`PC-006432`)

All timestamps are UTC on 2026-12-24. Paths are relative to the submission package directory.

## 2026-12-24T17:04Z–2026-12-24T17:20Z — Problem intake and initial prior-art search

- Read the authoritative statement of PC-6432 (*Does zero Bartnik mass over scalar-flat exteriors force local flatness?*), metadata (`conjecture`, `research_frontier`, `E2`, `status: open`, `verification: expert`, no official checking program), and submission guidelines.
- Checked accepted submissions in `commons_contributions.json` (3,698 solutions): 0 matches for `PC-6432` / `PC-006432`.
- Searched prior art and preprint registries:
  - INSPIRE-HEP: `refersto:recid:1728503` (10 citers of `1903.03822`), `refersto:recid:2685084` (4 citers of `2308.01202`), `refersto:recid:1742520` (8 citers of `1907.02039`). (An initial `refersto:eprint:1903.03822` query returned 1,629 spurious hits due to query syntax and was replaced by `recid`.) None resolve Conjecture 2.2.
  - OpenAlex: citers of `W2922381709` (11) and `W4400725182` (9), 2025–2026 title/abstract `Bartnik` (58 total, top 50 inspected), 2019–2024 `Bartnik` with scalar/vacuum/horizon/zero/positivity (46), plus keyword queries (`Conjecture 2.2`, `Remark 2.3`, `Lohkamp`, `bag of gold`, `Berger sphere`, `Initial data engineering`). None resolve Conjecture 2.2.
  - Semantic Scholar returned HTTP 429; stopped querying it.
  - `airr.science` index: 0 hits for `bartnik`.
  - `mathpreprints.org`: 0 hits in cached index; diffed live `sitemap.xml` (494 entries, 24 new; 19 descriptive slugs and 5 opaque IDs fetched, all unrelated condensed-matter papers).
  - `palomar-registry.org`: `q=bartnik` returned 0 entries; `q=scalar-flat+mass` returned 1 unrelated entry (`PALOMAR-2026-12-18-000029`).
  - `zenodo.org`: `Bartnik AND scalar` returned 1 unrelated entry (`10.5281/zenodo.24741334`).
  - `aixiv.online`: `sitemap.xml` (19,810 entries; `2612.06432` unrelated matrix-exponential paper); web search for `Bartnik` returned 0 relevant hits (only cosmological splitting papers).
  - `hexagonmath.org`: inspected `sitemap.xml` and checked `2610.00435v1` and `2612.04974v1` (unrelated); web search found only background citations.
  - `lefttosolve.com`: 0 hits.
- Fetched and inspected primary PDFs (sequentially, respecting `arxiv.org` `robots.txt` and crawl delay) and extracted text with `pdftotext` 26.07.0:
  - `arXiv:1903.03822v1` (confirmed v1 only via `/abs/`), `2308.01202v1`, `2302.07414v3`, `2609.28101v1` (unrefereed; not used as premise), `2401.05128v1`, `gr-qc/0301073v2` plus published Numdam PDF of Chruściel–Delay (2003, *Mém. Soc. Math. Fr.* 94), `gr-qc/0403066v2`, `math-ph/0212025v3` plus published PDF of Miao (2002), `1104.2258v2`, `1408.4431v1`, `math/0301047v1`, `1907.02039v2`, published PDF of Corvino (2025, `10.5802/crmeca.275`), `2210.13960v1`, plus screened and excluded as non-resolving: `1102.5050v1`, `1904.05830v2`, `2007.00030v1`, `2602.12383v1`, `2608.29853v1`, `2609.21518v1`.
  - Also inspected `/abs/` pages for `2606.07864v2`, `2501.09149v1`, `2609.01540v2`, `2604.17599v2` (none address PC-6432).
- Verified all 23 published DOIs cited in `proof.md` (13 opened + 10 bibliography-cited classics) via Crossref metadata and `filter=updates:` (all returned 0 updates/errata; after an initial HTTP 429 with a placeholder `mailto:` user agent, switched to a plain user agent with pacing). Corrected two initially misremembered classic DOIs via OpenAlex/Crossref: Nirenberg (1953) is `10.1002/cpa.3160060303` and Milnor (1976) is `10.1016/s0001-8708(76)80002-3`. Noted Crossref lists volume `1` for `10.24033/msmf.407`, while the published PDF cover and INSPIRE (611964) confirm volume `94`.

## 2026-12-24T17:20Z–2026-12-24T17:50Z — Proof design, discarded approaches, and exploratory SymPy checks

- Observed that in rotational symmetry, $R_g = 0$ on $dt^2 + f(t)^2 g_{S^2}$ conserves $f(1 - (f')^2) = 2 m_H$ even across $f' = 0$, so any counterexample with round boundary and $m_H > 0$ must break rotational symmetry (Proposition 6.4).
- Designed the localized harmonic-puncture counterexample on a closed scalar-flat $(S^3, g_0)$ with a conformally flat ball and a non-static enclosing annulus, avoiding IMP gluing and [CIP05, Theorem 1.2] (whose proof details are omitted).
- Discarded and replaced five intermediate ideas during verification:
  1. *Flattening a Berger sphere via $g_1 + t \zeta(x/\delta)\sigma_3^2$:* $\nabla^2 \zeta = O(\delta^{-2})$ leaves $\|R\|_{L^{3/2}} = O(1)$ rather than $o(1)$. Replaced by flattening in 1-jet-normal coordinates $\varphi_c$ where $g - g_{\mathrm{E}} = O(|x|^2)$, giving $|R| = O(1)$ and $\|R - r(c)\|_{L^{3/2}} = O(\delta^2)$.
  2. *Extending anisotropic $A_c$ directly across $-p$ in stereographic coordinates:* not smooth at $-p$. Replaced by the time-1 flow $\alpha_c$ of $\psi_1(|y|)(\ln A_c)y$ (equal to $A_c$ on $B_2(0)$ and $\operatorname{id}$ outside $B_4(0)$) composed with a compactly supported quadratic map $F_c$ (no Cerf–Palais theorem needed).
  3. *Berger sphere $g_{1,1,2}$ or Cotton-tensor real-analyticity for $\ker DR^* = \{0\}$:* exploratory SymPy showed the first-order Ricci-identity system on $g_{1,1,2}$ has rank 3 (needing an extra derivative), while analyticity requires handling $\{N = 0\}$. Replaced by triaxial $g_{1,2,3}$, where rows $(3,1,2), (2,1,2), (1,1,2), (1,1,3)$ give the rank-4 diagonal matrix $\operatorname{diag}(56/3, 20/3, -16/3, 4/3)$ with determinant $-71680/81$ directly at $C^3$ (scale-invariant).
  4. *Invoking [CD03, Theorem 8.6] directly for asymptotic gluing:* [CD03, eq. (8.7)] mixes $R^{-1}$ and $R^{-2}$ scaling for fixed center of mass and assumes Regge–Teitelboim parity. Replaced by self-contained Lemma 6.1 using $c = \Lambda \tilde{c}$ (as in [Cor25, §3.1.7, eq. (25)]), [CD03, Theorem 5.9], and Brouwer's fixed-point theorem, working for all $\alpha > 1/2$ without parity.
  5. *Relying on [Mia02] alone for $m^0_B \ge 0$:* [Mia02, p. 1164] assumes $M \setminus \Omega \cong \mathbb{R}^n \setminus B$. Added [LL15] (arbitrary orientable single-ended topology, picking $q'' \in (1/2, \min(1, q'))$ via Hölder so [LL15, Proposition 2.4]'s strict $q > 1/2$ holds while matching §3.1's $q = 1/2$ for Corollary 4.3) and [ST02, Theorem 3.1] (finitely many $C^2_{-1}$ ends, exact $H$).
- Verified exploratory SymPy calculations (Berger and triaxial $\mathrm{SU}(2)$, 3D Kulkarni–Nomizu, $(\lambda_a - \lambda_c)v_b = 0$, Schwarzschild staticity, and 2-point Brill–Lindquist equatorial Ricci eigenvalues).
- Drafted `verify.py` (8 suites, `fractions.Fraction` and `sympy` only).

## 2026-12-24T17:52Z–2026-12-24T18:05Z — Source re-audit, live prior-art re-check, and `verify.py` profiling

- Re-checked exact theorem/equation/page locators in the opened PDFs of [And19], [CD03] (noting the p. 28 target-weight notation $e^{s/x}$ vs. $\psi_{\mathrm{w}} = e^{-s/x}$ in eq. (5.11) and Proposition C.4, and checking all hypotheses of Propositions 3.16, 3.17(2), G.1, and Lemma G.3), [CIP05], [Cor25], [DS25], [Hin24], [LL15], [Mia02], [MS12], [MX19], and [ST02].
- Tightened Theorem 1(b) collar parameter from $s_1 \le 1/2$ to $s_1 < \min(1/4, s_0/3)$ so $f_\tau \in [3/4, 1]$ on all of $[0, 2s_1]$ for $\tau \in (0, 1]$, and verified Lemma 4.1 Step 4 quasilinearity (no $(\partial^3 h)^2$ term because $R(g)$ is affine in $\partial^2 g$).
- 18:00–18:02 UTC live prior-art and GitHub re-check:
  - `commons_contributions.json`: HTTP 200, `Last-Modified: Thu, 24 Dec 2026 15:42:32 GMT`, `ETag: "6b2d3d68-10b2dd3"`, 17,509,843 bytes, SHA-256 `95d3006512a602399be6f143d2e4a32dda306b7cf66f73dacb71ed74e4bf7463`, 3,698 solutions, 0 hits for `PC-6432` / `PC-006432`.
  - `palomar-registry.org/recent.json`: 0 hits for `bartnik`, `scalar-flat`, `6432`, `brill-lindquist`.
  - INSPIRE-HEP `refersto:recid:1728503`: still 10 citers, none resolving Conjecture 2.2.
  - `aixiv.online/sitemap.xml`: 19,812 entries (2 new since 17:15 UTC: `2612.10210` and `2612.10211`, both unrelated).
  - `hexagonmath.org/sitemap/2612-1.xml`: 2,164 entries (`2612.06432v1` is on $k$-prolific permutations, unrelated).
  - Read-only `gh issue list -R OpenRSI-Foundation/physics-commons --state all`: `"PC-6432"` returned 2 unrelated issues (`#6208` for PC-1686, `#4350` for PC-7596; not opened); `"PC-006432"` returned 0; `"Bartnik"` returned 16 issues (none for PC-6432, and catalog titles confirmed none duplicate PC-6432; none opened); latest 15 issues through `#6890` contained no PC-6432 submission.
  - Targeted web searches on `aixiv.online`, `hexagonmath.org`, and headline phrases returned no prior disproof.
- Fixed `verify.py` import reference (`sp.__version__`), replaced the Kelvin-transform check with an explicit chain-rule 2-jet (fixing a `p0` vs. `dp0` symbol collision), added a general 3D 2-jet verification of $R_{u^4 g} = u^{-5}(-8\Delta_g u + R_g u)$, and set `real=True` on coordinates substituted to `0`.
- First isolated run of `verify.py` hit the 180 s timeout. Per-suite profiling showed Checks 2–8 all passed (2.35 s, 12.93 s, 11.26 s, 7.73 s, 2.72 s, 1.42 s, 1.79 s), while Check 1 timed out on multivariate `sp.cancel` of `h_c(u)` containing `c`.

## 2026-12-24T18:44Z–2026-12-24T19:05Z — Final `verify.py` replays, manuscript drafting, and pre-freeze checks

- Replaced `h_c(u)` symbolic cancellation in Check 1 with exact 0/1/2-jets of $\sigma_a$ at $y = 0$ (independent of $c$) combined via exact chain and Leibniz rules, and added exact `Fraction` checks for the pole-separation and collar bounds (`17/70`, `26/35`, `7/64 > 1/16`, `3/4`, `15/16`).
- AST audit of `verify.py`: 0 float/complex literals, 0 `assert`, 0 `float`/`complex`/`evalf`/`N`/`eval`/`exec`/`open`/`mid`/`rad`/`quad`/`svd`/`simplify`/`solve` calls, 27/27 dict `.subs()` calls pass `simultaneous=True`, 0 `int/int` divisions, 0 negated comparisons.
- 2026-12-24T18:47:51Z–2026-12-24T18:49:56Z: ran 4 sequential clean-directory `env -i` single-threaded replays (`nice -n 10`, `ulimit -v 1572864`, `timeout 180`, `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`):
  1. `python3 -W error -I -B verify.py`: `rc=0`, 30 s, 943 B stdout, 0 B stderr.
  2. `python3 -W error -I -B -O verify.py`: `rc=0`, 30 s, 943 B stdout, 0 B stderr.
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`: `rc=0`, 34 s, 943 B stdout, 0 B stderr.
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`: `rc=0`, 30 s, 943 B stdout, 0 B stderr.
  All 4 outputs were byte-identical (SHA-256 `e78c28b8f80cfd3b63ce3ef79d428dabfa121ce8b433678ab671b2a220d66d1e`), saved to `check_output.txt`: `ALL CHECKS PASSED (585 exact checks)`. Check 1 reported nonzero `Gamma^1_{23}(0)=(c - 2)*(c + 2)/(2*c)`, `Gamma^2_{13}(0)=-(c - 1)*(c + 1)/(2*c)`, `Gamma^3_{12}(0)=3/(2*c)`.
- Drafted `proof.md`, `README.md`, `issue_draft.md`, and `log.md`.
- 2026-12-24T19:03Z: ran 2-pass `pdflatex -interaction=nonstopmode -halt-on-error` on all extracted math from the 4 Markdown files (0 errors, 0 warnings, 0 overfull/underfull boxes, 0 leftover `$`), verified 24/24 references cited in non-table body prose, 0 malformed GFM table rows, 0 10-gram overlaps of `proof.md` prose against all 22 extracted source PDF texts, and clean encoding/whitespace. Applied minor notation/locator polishes (`P_{11} < P_{33} < P_{22}`, `g_r` at `r = 0`, `C_r`, `sup_{q in D}`, `[MX19, §1, p. 4, eq. (1.10)]`, `Ric nonzero`, ISO UTC timestamps in `log.md`) and re-ran `pdflatex` and hygiene checks.
- 2026-12-24T19:03:12Z: final live check of `commons_contributions.json` (HEAD HTTP 200, `17,509,843` bytes, `Last-Modified: Thu, 24 Dec 2026 15:42:26 GMT`, `ETag: "6b2d3d62-10b2dd3"`) and read-only `gh issue list` (`"PC-6432"`: only the same 2 unrelated issues `#6208` and `#4350`, not opened; latest 10 issues through `#6898`: no PC-6432 submission).
