# Work Log — PC-2858

All timestamps are UTC on 2026-12-24. Paths are relative to the package directory.

## 2026-12-24T03:32Z — Problem review and initial prior-art / collision checks

- Read the authoritative statement of PC-2858 (PC-002858, https://openrsi.foundation/openrsi-physics/#commons/p/PC-2858): uniqueness of the $f$-invariant Borel probability measure of Kolmogorov–Sinai entropy $\log \lambda_1$ for a birational self-map $f : X \dashrightarrow X$ of a smooth connected complex projective surface with $\lambda_1 > 1$ (no checking program; expert verification).
- Read-only GitHub issue search on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-2858" OR "PC-002858"`: 0 results.
  - `"2610.28617" OR "2611.32875" OR "2109.04185" OR "2402.01178"`: 1 result, closed issue 6092 for a distinct problem (PC-2866), left unopened.
  - `birational entropy`: 0 results.
- Checked live `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` via HTTP HEAD (HTTP 200, `etag: "6b2c7312-e37d5c"`, `content-length: 14908764`, 3,319 solutions, sha256 `0693c13235529e6fdec0cf58519a097a190d963d942f52f75a58384b3e1e564d`): 0 matches for `PC-2858` / `PC-002858` and 0 matches for `birational`, `2610.28617`, `2611.32875`, or `Diller`.
- Checked preprint/problem registries (respecting `robots.txt` on every host; no `/search` or gated API endpoints fetched on Hexagon or aiXiv):
  - AIRR index snapshot (2,942 entries): 5 keyword hits, all unrelated.
  - mathpreprints.org: 423-paper snapshot scanned (13 matching-title rows, all unrelated); live `sitemap.xml` had 435 URLs (426 paper IDs + 9 non-paper pages); the 3 new IDs (`DZRNS.CQTFG`, `PZGJZ.CTNMR`, `ZQKPK.GLXHJ`) were fetched (HTTP 200) and are all Hubbard-model physics (unrelated).
  - Palomar API (`trust=all`, no `limit`): `birational` returned 3 unrelated entries (`PALOMAR-2026-12-19-000117`, `PALOMAR-2026-12-06-000037`, `PALOMAR-2026-09-01-000008`); `meromorphic entropy`, `maximal entropy surface`, `2610.28617`, `2611.32875`, `Dujardin`, and `PC-2858` returned 0; `recent.json` (584,775 bytes) had 0 matches.
  - Zenodo: `birational AND entropy` (4 unrelated), `meromorphic AND "maximal entropy"` (3 older 2002–2010 Guedj/Diller–Guedj records: 1039799, 1039761, 1039773), `birational AND "adapted" AND measure` (0), `"2610.28617" OR "2611.32875"` (0), `"PC-2858" OR "PC-002858"` (0).
  - LeftToSolve: `birational entropy` (619 total, 8/30 sampled algebraic-geometry entries, unrelated), `maximal entropy birational` (2,393 total, 2/30 unrelated), `Dujardin` (1, `arxiv-2402.06771`, braids, unrelated), `Diller Guedj` (2, `mo-403605` and `mo-431910`, both unrelated), `2610.28617` (0 exact), `2611.32875` (0 exact).
  - aiXiv: live `sitemap.xml` had 19,358 URLs vs. 19,344 in earlier snapshot; all 14 new `/abs/` pages fetched (HTTP 200), all unrelated.
  - Hexagon: web search found `2612.05932v1` and `2612.05178v1` (Mahler growth, unrelated). At 04:12Z–04:20Z, diffed live `sitemap/2612-0.xml` (17 new versioned URLs, all 17 titles checked, unrelated) and `sitemap/2612-1.xml` (1,873 URLs, 178 new URLs / 148 new base IDs starting at `2612.06446`); scanned public `/list/2612` pages 26–28 (covering `2612.06250`–`2612.06989`, 657 titles; 1 hit, "Undecidability of Birational Equivalence in a Smooth Projective Family", unrelated).
  - OpenAlex and Semantic Scholar: live API calls returned HTTP 429 (not bypassed). Earlier OpenAlex citation snapshots showed `2610.28617` (`W7223120528`) had 1 citer (`2611.32875`), `2611.32875` (`W7239728562`) had 0 citers, and `2109.04185` (`W4226032165`) had 18 citers (12 in 2026, all inspected; only `2610.28617` relevant).
  - Crossref: confirmed `10.4171/jems/1767` is Lima–Obata–Poletti (2026, online first, `arXiv:2405.04676v2`), distinct from a solution of PC-2858. Title queries and web search (including checking `arXiv:2609.36105`, which covers complex Hénon maps only) found no prior resolution of PC-2858.

## 2026-12-24T03:35Z–04:14Z — Primary literature inspection

- Downloaded and inspected primary sources (arXiv requests restricted to `/abs` and `/pdf`, paced at least 16 s apart; Numdam `/item/` checked against `robots.txt`; CNRS user-page PDF `Birational-v3.pdf` fetched with HTTP 200 after checking user-site `robots.txt` returned 404, without bypassing the root GitLab sign-in redirect):
  - Publisher PDFs via Numdam: DDG III (`ASENS_2010_4_43_2_235_0.pdf`), Buff (2011, `AFST_2011_6_20_1_203_0.pdf`).
  - arXiv PDFs: `math/0310002v1` (BD05), `0803.0955v3` (DDG I), `0805.3842v2` (DDG II, including rendered PDF pages 24, 28, 29), `math/0601216v2` (DG09, including rendered PDF page 18), `math/0303271v2` (DS05c), `math/0406367v2` (DS05a), `math/0703702v2` (DS09), `0804.0860v1` (DS10), `math/0409557v2` (Duj06), `2109.04185v2` (Duj23), `1009.5796v1` (dTD12), `0806.4284v1` (dTV10), `1304.6955v1` (Vig15), `1601.03910v1` (DNT17), `1505.03559v2` (JR18), `2402.01178v1` (dTV24), `2405.04676v2` (LOP26), `2610.28617v2` (LZ26), `2611.32875v1` (Li26).
  - Author preprint PDF: Gauthier–Vigny `Birational-v3.pdf` (published as DOI `10.1007/s11854-025-0401-4`, 2025).
- 04:19Z–04:34Z: Verified bibliographic metadata and DOIs via Crossref (an initial query batch returned HTTP 429 and was stopped; subsequent paced requests returned HTTP 200). Ran Crossref `filter=updates:` on all 17 cited published DOIs (4 individual calls plus 1 batched call covering the remaining 13 plus 3 additional checked DOIs): all returned HTTP 200 with `0` updates/errata.

## 2026-12-24T03:45Z–04:30Z — Proof development and discarded approaches

- **Discarded approach 1 (universal adaptedness):** Attempting to prove every MME of every birational surface map is adapted fails in general. DDG II (§4.4, Corollary 3.6), DDG III (Theorem B, pp. 238, 240), and DG09 (Proposition 5.4, Theorem 6.1) yield quadratic birational maps of $\mathbb{P}^2$ with finite dynamical energy and a non-adapted mixing MME. Recorded an explicit verified parameter $\theta_* = \sum_{j=1}^\infty (2 M_j)^{-1}$ ($M_1 = 2$, $M_{k+1} = 2 M_k^2 \cdot 2^{2^{3 M_k / 2}}$) in Proposition 1.4, attributed to those works.
- **Discarded approach 2 (transfer-operator compactness on arbitrary positive closed currents):** Blocked by exceptional curves (e.g., $(f^{-1})^*[L_\infty] = d[L_\infty]$ for Hénon maps).
- **Discarded approach 3 (single-level higher-order mixing with $p = m = \sqrt{N}$):** Yields only $e^{-c\sqrt{N}}$ and a deficit $O(1/\log(1/\delta))$, insufficient to beat local entropy $O(\log\log(1/\delta)/\sqrt{\log(1/\delta)})$. Replaced by uniform two-sided decoupling (constant independent of $|A|, |B|$) plus a dyadic bootstrap on sparse sets $S_k$ ($|S_k| = 2^k$) with shift averaging, giving deficit $\frac{\log \lambda}{100 \log\log(1/\delta)}$.
- **Discarded approach 4 (box subdivision near $I(g)$):** Subdividing $B(I, 2^{-k})$ into $2^{4 B k}$ boxes costs $O(\int -\log d \, d\nu)$. Replaced by a single smooth exterior cutoff in Lemma 4.1, reducing the per-visit log-cost to $O(\log\log(1/\rho))$.
- **Discarded approach 5 (Gromov's algebraic lemma near $I(f)$ and dominating $dd^c$-nonclosed currents via a Green kernel):** Blocked by blow-up of derivatives at $I(f)$ and wrong sign of the negative Green kernel on $\mu_-$.
- **Successful proof architecture (extended from $\mathbb{P}^2$ to all smooth connected complex projective surfaces $X$):**
  - Self-contained forward-ball lemma (Lemma 2.6) proving symmetry of $\mathrm{(BD)}$ and of $\mathrm{(SE)}$ (with exponent $A \mapsto A + 1$) without excluding spurious indeterminacy points.
  - Self-contained uniform energy bounds (Lemma 3.2) via local mollification and $dd^c(du_j \wedge d^c u_j) = -(dd^c u_j)^2$, avoiding generalized Monge–Ampère convergence and spurious-point assumptions.
  - Blow-up diagonal kernel $K' = \pi_*(\varphi_0 \eta - \sigma_0)$ on $X \times X$ (following [DS10]) dominated in both signs by the positive $(1,1)$-kernel $W = \pi_*((-\varphi_0)\eta_+)$, with $\widetilde U_R(y) \le C_K (-\tilde g_R(y) + 1)$ via the $\mathbb{R}^4$ Newtonian potential (Lemma 3.4).
  - Uniform two-sided exponential decoupling (Proposition 3.5) and dyadic bootstrap (Theorem A(1)), using Markov's inequality rather than Birkhoff on $g^{N_0}$ to avoid assuming ergodicity of iterates.
  - Unified smooth $dd^c$ volume-propagation lemma (Lemma 4.1) covering good blocks, bad exterior-cutoff steps, and separated jumps, yielding Theorem A(2), Corollary 1.2, Theorem B, and Theorem C (with Lemma 4.2, uniform Green-measure tail, and Kac-type orbit disjointness).
  - Note on a detail caught during drafting: for Proposition 1.4, an initial draft series $\frac{1}{2} + \sum (2 M_j)^{-1}$ with only $2 M_j \mid M_{j+1}$ did not immediately forbid $n s_k \equiv \frac{1}{2} \pmod 1$ for $0 < n < M_k$; dropping the leading $\frac{1}{2}$ and taking powers of $2$ with $M_{k+1} = 2 M_k^2 \cdot 2^{2^{3 M_k / 2}}$ makes $2 M_k s_k$ odd and coprime to $2 M_k$, verified exactly. Also caught and documented the $abc \ne -1$ condition ($\det M = (abc + 1)^2$) for the Diller–Guedj base locus, and separated $\mathrm{(S_+)}$ vs. $\mathrm{(S_-)}$ carefully.

## 2026-12-24T04:34Z–04:50Z — Drafting and verification

- Wrote `proof.md`, `verify.py`, `README.md`, `issue_draft.md`, and `log.md`.
- Ran `verify.py` (Python 3.13.18, SymPy 1.14.0) from a clean directory under four invocations (single-threaded, `ulimit -v 1500000`):
  - `python3 -W error -I -B verify.py` -> exit 0, `ALL 313181 CHECKS PASSED` (308,469 exhaustive interval-counting cases), 792 bytes, sha256 `ee761d9c5f56ed9ee252c97daa6929331671edffbd03418fe46f90737770fb24`.
  - `python3 -W error -I -B -O verify.py` -> exit 0, byte-identical.
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` -> exit 0, byte-identical.
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` -> exit 0, byte-identical.
  - Saved output to `check_output.txt`.

## 2026-12-24T04:53Z–05:01Z — Final collision re-check, LaTeX check, and polish

- Re-checked GitHub issues on `OpenRSI-Foundation/physics-commons` (`--state all`): `"PC-2858" OR "PC-002858"` returned 0 results; `birational entropy` returned 0 results.
- Re-checked live `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (updated 2026-12-24T04:12:57Z, HTTP 200, `etag: "6b2c9bc9-ec225d"`, `content-length: 15475293`, 3,356 solutions, sha256 `6da392da68f703145721ca5a36793b6b7435daaa65dec2b23e659c243908c267`): 0 matches for `PC-2858` / `PC-002858` and 0 solution hits for `birational`, `2610.28617`, `2611.32875`, or `Diller`.
- Note: OpenAlex and Semantic Scholar were not re-queried after the earlier HTTP 429 (OpenAlex reset window is after 05:28Z; not bypassed).
- Polished minor wording in `proof.md` (Section 2.3 variational-principle phrasing, Section 6 item 2 phrasing, chart-constant notation $c_{\mathrm{ch}}$ separated from $c_0$, explicit $b - a \ge 2m$ in Lemma 3.3(3), and `2405.04676v2` version tag) and `issue_draft.md` (qualified Favre and Diller–Guedj parameter scope in `Result:`).
- Compiled all extracted display and inline math from `proof.md` (106 display, 3,470 inline), `README.md` (0 display, 137 inline), and `log.md` (0 display, 56 inline) with `pdflatex` (pdfTeX 3.141592653-2.6-1.40.29, TeX Live 2026; `amsmath`, `amssymb`, `amsthm`): 106 display and 3,663 inline expressions total, 0 stray dollar delimiters, exit 0, 0 errors, 0 warnings (84 pages).
