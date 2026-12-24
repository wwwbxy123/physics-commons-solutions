# Work Log — PC-6267 (PC-006267)

All timestamps are UTC on 2026-12-24. All GitHub and registry queries were strictly read-only.

## 1. Problem Intake and Collision Checks

- **2026-12-24T00:50Z** — Read the authoritative PC-6267 statement (`open_problem`, E1, status `open`, `verification: expert`, no official checking program, no milestones). Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-6267
- **2026-12-24T00:51:58Z** — Checked `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (HTTP 200, `content-length: 14734703`, `last-modified: Wed, 23 Dec 2026 23:13:57 GMT`, `etag: "6b2c55b5-e0d56f"`, 3,306 accepted solutions). Regex `\bPC-0*6267\b`: 0 hits. (Related distinct entry: issue 1866 on PC-6266, grade A.)
- **2026-12-24T00:51:58Z** — Read-only `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 50`:
  - `"PC-6267" OR "PC-006267"`: 0 hits.
  - `"2410.13093" OR "2611.17542"`: 0 hits.
  - `"pseudo-rotation" OR "action-matched ellipsoid" OR "Anosov-Katok"`: 4 hits, all on distinct problems (issue 2123 OPEN on PC-6266, issue 1866 CLOSED on PC-6266, issue 2730 CLOSED on PC-701, issue 6104 OPEN on PC-9714). None of their repositories were opened.

## 2. Prior-Art and Registry Searches

- **2026-12-24T00:52Z–01:03:20Z** — Searched preprint registries, arXiv, and citing literature:
  - **Palomar** (`https://data.palomar-registry.org/api/v1/results?trust=all&q=...`, 8 queries: `pseudo-rotation`, `pseudorotation`, `Reeb ellipsoid`, `2410.13093`, `dynamically convex Reeb`, `symplectic ellipsoid`, `Anosov Katok`, `Banach Mazur symplectic`): 0 entries each; `recent.json` (551,781 chars): 0 hits.
  - **AIRR index** (two snapshots checked, including 7,832,717-char snapshot): 0 hits for `pseudo-rotation`, `pseudorotation`, `2410.13093`, `2611.17542`, `Anosov-Katok`, `dynamically convex`, `symplectomorph`, `Brjuno`, `Besse`, `2312.07363`, `2102.04970`; 1 `Reeb` hit was unrelated (Hirche and Reeb, quantum Holevo information); 41 generic `ellipsoid` hits.
  - **mathpreprints.org**: 418 previously indexed entries checked (0 hits); live `https://mathpreprints.org/sitemap.xml` (426 URLs) yielded 6 new pages (`ZQKPK.GLXHJ`, `WLWHW.CSJJW`, `QHGFB.WGTCC`, `MZHBT.JWKZG`, `DTJMF.RSSJK`, `FGCCZ.WNDZQ`), all fetched and unrelated (Hubbard, CSPs, Bresinsky, Bloch functions).
  - **LeftToSolve** (`https://lefttosolve.com/api/problems?q=...` for `pseudo-rotation` [6], `Reeb` [30], `2410.13093` [30], `ellipsoid symplectomorphic` [30]): top results unrelated.
  - **Zenodo API** (`https://zenodo.org/api/records`): initial request with a browser `User-Agent` returned HTTP 403; retried with default `urllib` header and `Accept: application/json`: `"pseudo-rotation" AND Reeb` (0), `"pseudo-rotation" AND ellipsoid` (0), `"2410.13093"` (0), `symplectomorphic AND ellipsoid AND Reeb` (0).
  - **Hexagon and aiXiv** (respecting `robots.txt`; no `/search` or gated `/api/papers` fetched): inspected `hexagonmath.org/sitemap.xml` (6 sub-sitemaps) and `aixiv.online/sitemap.xml` (19,344 URLs), plus web search on `aixiv.online` (no match).
  - **Semantic Scholar**: citation endpoint for `2410.13093` and `2611.17542` returned HTTP 429 (not bypassed). Instead inspected OpenAlex 2026 citers of `2410.13093` (`W4403579121`, 34 total, all 25 from 2026 checked by title) and read abstracts of `2612.27157`, `2611.17542`, `2606.13372`, `2605.12958`, `2607.15546`, `2605.25965`, plus `2512.21393`, `2611.40449`, `2610.09986`, `2611.25362`, `2606.20468`, `2403.07863`, `2412.09555`, `1204.4694`, `1701.02262`, `2003.10155`, `2309.04576`. No resolution of PC-6267 found.
  - **arXiv search** (9 queries via `arxiv.org/search`, completed `01:03:20Z`): `exotic ellipsoid` (10; found `2312.07363`), `unseen symplectic boundaries` (2; found `math/0010288`), `Besse pseudo-rotation` (1 unrelated), `pseudo-rotation ellipsoid` (6 unrelated), `pseudo-rotation contact` (19; found `2309.04576`, `2207.07319`, `2102.09533`), `two closed Reeb orbits ellipsoid` (2; found `2102.04970`, `0707.1068`), `exponentially Liouville Reeb` (6 unrelated), `Bramham Zhang pseudo-rotation` (2; `2301.04486`, `1708.02529`), `Banach-Mazur contact form` (4; `2312.07363`, `2311.06421`, `2009.07369`, `2001.05094`).
  - **Key prior-art discovery**: Abbondandolo--Benedetti--Edtmair (`2312.07363v1`, Duke Math. J. 174 (2025), 1567--1646, Theorems A.1 and A.3) already prove that 4D Anosov--Katok exotic ellipsoids have interiors symplectomorphic to open ellipsoids using McDuff's 4D connectedness theorem, and explicitly note their proof uses 4D-only results (also noted in `2605.25965v1`, Section 3.1.1). Also noted that `1906.03299` is an unrelated paper (PyramNet); Ginzburg--Gürel--Mazzucchelli is `1909.03310` (not cited in the final proof).
- **2026-12-24T01:37:25Z** — Retried the remaining two Zenodo queries with `Accept: application/json`: `"Anosov-Katok" AND symplectic` (0), `"Banach-Mazur" AND symplectic AND ellipsoid` (1 unrelated record, ID 24053307). Ran a domain-scoped web search on `hexagonmath.org` for `Reeb pseudo-rotation ellipsoid symplectomorphic`: no matching paper (only unrelated ellipsoid filling/ball packing and short Reeb orbit items).

## 3. Primary Sources Opened and Crossref Checks

- **2026-12-24T01:00Z–01:45Z** — Downloaded and inspected the 16 cited sources listed in `proof.md` Section 8.2:
  - arXiv LaTeX sources: `2410.13093v4`, `2611.17542v1`, `2312.07363v1`, `2102.04970v4`, `2106.12512v3`, `1509.06906v1`, `1901.10617v3`, `2012.05389v2`, `2206.07847v2`, `0801.4665v3`, `1305.0230v3`, `1309.6425v2`, `2301.04486v2`.
  - Preprint PDF: `2605.25965v1` (context only).
  - Numdam publisher PDFs: Fayad--Krikorian (2009, DOI 10.24033/asens.2093) and Eliashberg (1992, DOI 10.5802/aif.1288).
  - Verified theorem numbering directly from LaTeX environment counters (`[CGHHL23]` Thm. 1.2, Cor. 1.3, Thm. 1.5, Rem. 1.7, Rem. 1.9, Def. 4.3, Rem. 4.4, Sec. 5; `[FH25]` Def. 1.6, Prop. 2.8; `[AFLXZ20]` Thm. C, Thm. 4, Lem. 3.1, Lem. 3.2; `[MR23]` Thm. 1.1; `[CGM20]` Thm. 1.5, Thm. 4.4(iii); `[Edt24]` Thm. 3.9; `[McD09]` Cor. 1.6(i); `[McD15]` Case (II); `[MO15]` Thm. 1.2.12; `[FK09]` Cor. 1; `[ABE25]` Ex. 1--2, Thms. A.1 and A.3, Rem. A.2; `[Eli92]` Thms. 2.4.1--2.4.2, Cor. 2.4.3).
  - Verified Crossref metadata and `filter=updates:<DOI>` = 0 for all 13 cited DOIs. (Earlier mistyped DOI probes `10.24033/asens.2094` and `10.1007/s00222-017-0738-z` were discarded.)
  - Confirmed `2410.13093v4` comment ("to appear in Annals of Mathematics") and `2605.25965v1` version on `arxiv.org/abs` (at `2026-12-24T02:16Z`).

## 4. Proof Development, Abandoned Routes, and Corrections

- **Abandoned routes**:
  - Using Bramham (2015) `1204.4694` directly for all $n = 2$: the $C^0$ periodic approximants are not area-preserving and $C^0$-closeness does not control return-time spikes; global Diophantine $n = 2$ remains blocked by Herman-type open questions.
  - Abstract Baire-generic $n = 2$ via Arzelà--Ascoli and $C^r$ ECH/Taubes compactness: superseded by the explicit all-non-Brjuno $C^\infty$ proof of Theorem 2.
  - Counterexample search via $\operatorname{Cont}^+ \setminus \operatorname{Cont}_0$ or $\operatorname{Vol}(W) \ne \operatorname{Vol}(E(A))$ in $n \ge 3$: no valid obstruction or construction found.
  - Claiming $n = 2$ Anosov--Katok or the 4D exhaustion as new: dropped after finding `[ABE25]`, which is credited explicitly.
- **Issues caught and corrected during drafting**:
  1. Corrected the return-map primitive sign to $P^*\lambda_2 - \lambda_2 = +d\tau_P$.
  2. Placed $\psi_t$ on the right in $\zeta_t = \varphi_K^t \circ \psi_t$ (Lemma 4.2) so $M_t = K$ near both endpoints and $F_0(1 + u, w) = F_0(u, w)$ holds smoothly on $u \in [0, 1/3]$.
  3. Replaced $\gamma_j, \delta_j \to 0$ by summability $\sum_{j=0}^\infty (\gamma_j + \delta_j) < \infty$ in Theorem 4.
  4. In Lemma 2.1 path smoothing, ran Moser in $u \in [0, 1]$ on $\omega_0 + u(g_s^*\omega_0 - \omega_0)$ rather than in $s$, preserving both endpoints ($\mu_{0,1} = \mu_{1,1} = \operatorname{id}$).
  5. In Proposition 5, replaced a naive Gauss-map argument (which fails for developable hypersurfaces in $n \ge 3$) by induction on face dimension $|I|$ and extremizing $h(\mu)/\langle w, \mu\rangle$ for $w \in \mathbb{Q}^I_{>0}$ near $w_0$.
  6. In Lemma 3.2, separated $U_{1/2}$ from $U$ to ensure $R_t$-equivariance and $R_t(M') = M'$, corrected the frame-inversion index to $a_{ji} = (J^{-1})_{ji}$ and $\|J_0^{-1}\| \le \sqrt{3}B < 2B$, and used $\tilde{f}^0 = \operatorname{id}$ in Lemma 3.1(1) to avoid a radial-projection loss.
  7. In Lemma 5.1, used the inward cone $e_\pm = n \pm \frac{1}{2}n^\perp$ for $C^1$ interpolation up to $\partial\mathbb{D}$, and applied `[AFLXZ20, Lemma 3.1]` to $\bar{f}^{\pm p}$ so the rotation-number residue $\varepsilon_0$ is strictly positive.
  8. In Lemma 5.2, chose $r_{i+1} = r_i H^{r_i}$ so $r_i \mid r_{i+1}$ (ensuring an exact integer quotient in `[AFLXZ20, Theorem C]`), included a chart-norm equivalence constant $C_g$, and gave a self-contained proof of the block extraction (following `[AFLXZ20, Lemma 3.2]`).
  9. In Theorem 3, straightened and Floquet-linearized both prime orbits and used the $4$-periodic map $P(\theta, u) = (\sin(\frac{\pi}{2}u) e^{2\pi i \theta}, \cos(\frac{\pi}{2}u))$ so $F \in \operatorname{Diff}^\infty_0(\mathbb{A})$ satisfies the intersection property and $C^{s_0}$-closeness on all of $\mathbb{A}$ (not only $\mathbb{T} \times [0, 1]$), and accounted for the half-turn shift $P(\theta, 4 - u) = P(\theta + \frac{1}{2}, u)$ at $u = 3$.
  10. In Corollary 4a, approximated an intermediate $B$ with $\mathbb{Q}$-independent $1/B_i$ (Kronecker's theorem) by $p_i / (LM)$ with $p_i = L m_i + 1$, $L = K \cdot (m_n)!$, ensuring both pairwise coprimality and approximate orbit density on $T_{\mathrm{Cl}}$ for all $n \ge 2$.
  11. In a proofreading pass on `proof.md`, resolved minor symbol collisions ($K_t \to H_t$ in Lemma 2.0, averaged $G \to \bar{\nu}$ in Lemma 3.2, $g_0 \to \tilde{g}$ and $g_{\mathrm{init}}$ in Lemma 4.2, $U_1, U_2 \to \mathcal{U}_1, \mathcal{U}_2$ and $R_1 \to R_{\mathrm{rem}}$ in Section 6, $\alpha_j \to \beta_j$ in Theorem 4), made the $\psi_0$ collar interpolation and $|v_1 - u_1| < U_0$ bound explicit in Lemma 4.2, and removed stray typos in Sections 5 and 6.

## 5. Verification Runs

- **2026-12-24T02:12Z–02:14:48Z** — Copied `verify.py` into a clean directory and ran four single-threaded offline replays (Python 3.13.18, SymPy 1.14.0; `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`):
  1. `python3 -W error -I -B verify.py` — exit 0, empty stderr, 508 bytes stdout.
  2. `python3 -W error -I -B -O verify.py` — exit 0, empty stderr, 508 bytes stdout.
  3. `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py` — exit 0, empty stderr, 508 bytes stdout.
  4. `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py` — exit 0, empty stderr, 508 bytes stdout.
  - All four outputs were byte-identical (SHA-256 `0d0f4a9f2e309ad98c6a7daf94ddd4ee2d1eb8b71d1945b276ad2e3ef53ada8a`), reporting `ALL CHECKS PASSED (5/5 sections)`. Saved verbatim to `check_output.txt`.
- **2026-12-24T02:17:44Z–02:19Z** — Final read-only collision re-check: `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` had updated (`last-modified: Thu, 24 Dec 2026 01:19:14 GMT`, `etag: "6b2c7312-e37d5c"`, 14,908,764 bytes, 3,319 accepted solutions); downloaded and checked: 0 hits for `\bPC-0*6267\b` and 0 hits for `2410.13093` (only distinct issue 1866 on PC-6266 matched `pseudo-rotation`). Re-ran `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --limit 20 --search '"PC-6267" OR "PC-006267"'`: 0 hits.
