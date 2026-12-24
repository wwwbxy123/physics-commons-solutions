# Work Log — PC-1595

All timestamps are UTC. All paths are relative to the submission package.

## 2026-12-24T00:29:37Z — Problem intake and initial prior-art / collision checks

- Read the authoritative statement of PC-1595 (PC-001595, `open_problem`, `partially_resolved`, `verification: expert`, no checking program, no milestones): whether Hutchings' first elementary symplectic capacity $c_1$ (alternative ECH capacity $c_1^{\mathrm{Alt}}$) is finite for every compact four-dimensional Liouville domain $(X, \lambda)$.
- Checked Physics Commons accepted contributions feed (`https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`, HTTP 200, `content-length: 14734703`, `last-modified: Wed, 23 Dec 2026 23:13:53 GMT`, `etag: "6b2c55b1-e0d56f"`): 0 matches for `PC-1595` / `PC-001595`, `2201.03143`, `2605.12958`, `2606.28316`, `2608.19042`, `2512.05523`, `alternative ech`, `hutchings`, or `beiner`; 1 unrelated match for `elementary symplectic` ("elementary symplectic rank formula").
- Read-only GitHub issue search on `OpenRSI-Foundation/physics-commons` (`--state all`):
  - `"PC-1595" OR "PC-001595"`: 1 unrelated hit (issue 5736, Lieb–Schultz–Mattis).
  - `"2201.03143" OR "2605.12958" OR "2606.28316" OR "2608.19042" OR "2512.05523"`: 0 hits.
  - `"alternative ECH" OR "elementary symplectic" OR "Hutchings" OR "Beiner" OR "symplectic capacity" OR "symplectic capacities"`: 2 unrelated hits (issue 2845 on PC-6847, issue 3266 on PC-1472).
  - `"Liouville domain" OR "Liouville domains" OR "embedded contact homology" OR "2208.01767" OR "2610.34062"`: 0 hits.
- Checked preprint and result registries (no prior solution found):
  - AIRR index snapshot (2,897 items): 0 hits for `hutchings`, `beiner`, `reeb`, `holomorphic curve`, `contact homology`, and the five key arXiv IDs; 3 unrelated `symplectic` co-occurrences (`ARR-2026-3SNZ2B0GEF8VZRCM`, `ARR-2026-0JJ3E3245V8PBRTD`, `ARR-2026-3CBHQHXKXX9VPRWM`).
  - `mathpreprints.org`: 0 relevant hits in 418 indexed entries (sole `math.SG` entry `JXRWL.IXWBC` is on ellipsoid filling / ball packing); live `sitemap.xml` (426 entries) had 6 additional IDs (`ZQKPK.GLXHJ`, `WLWHW.CSJJW`, `QHGFB.WGTCC`, `MZHBT.JWKZG`, `DTJMF.RSSJK`, `FGCCZ.WNDZQ`), all inspected and unrelated.
  - Palomar registry (`api/v1/results?trust=all&q=...`): 0 hits for `symplectic capacity`, `Hutchings`, `alternative ECH`, `Beiner`, `contact homology`; 2 unrelated hits for `Liouville domain` (`PALOMAR-2026-12-16-000035`, `PALOMAR-2026-10-11-000008`).
  - Zenodo: 1 unrelated hit for `Hutchings AND symplectic AND capacity` (record 23302018, systolic ratio of a simplex); 0 hits for `Liouville AND ECH AND capacity`, `"alternative ECH"`, `"elementary symplectic" AND capacity`, `Beiner AND symplectic`, and the key arXiv IDs.
  - LeftToSolve (`api/problems?q=...`): `Hutchings` (5), `symplectic capacity` (3), `Liouville domain` (13), `Beiner` (0), `ECH` (17, all 17 titles inspected at 01:08Z) — all unrelated.
  - Hexagon and aiXiv (respecting `robots.txt`, without querying disallowed `/search` or gated API endpoints): `hexagonmath.org` sitemap plus web search returned 3 unrelated symplectic items; `aixiv.online` sitemap (19,344 entries) and 50 newest `math.SG` listings (Nov–Dec 2026) returned no relevant results.
  - arXiv searches and source/abstract checks: inspected `2201.03143v3`, `2208.01767v3`, `2512.05523v1`, `2605.12958v1`, `2606.28316v2`, `2608.19042v2`, `2610.34062v2`, `2612.27157`, `2611.14691`, `2608.16625`, `2510.06496`, `2609.25465`, and `2603.29253`; Crossref also checked `10.1112/topo.70055` and `10.4171/cmh/624` (both unrelated, 0 updates).
  - Semantic Scholar citation API: `2606.28316` returned 0 citations; `2201.03143`, `2605.12958`, `2608.19042`, `2512.05523`, and `2208.01767` returned HTTP 429 (rate-limited; a later polite retry on `2608.19042`, `2605.12958`, and `2201.03143` also returned HTTP 429, so citation coverage relied on arXiv searches, Crossref, web search, and direct inspection of recent 2026 preprints).

## 2026-12-24T00:40Z–01:03Z — Exploration, discarded approaches, and proof discovery

- **Discarded approach 1 (Mitsumatsu Anosov Liouville domain $[-1, 1] \times M_A$):** Tested scaling the compatible almost complex structure parameters $a \to 0$ or $a \to \infty$ near the skeleton $\{t = 0\}$. Found explicit $O(1)$-area cylinders (wrapping the Anosov $S^1$ orbit for small $a$, and a $T^2$ lattice vector for large $a$); abandoned.
- **Discarded approach 2 (Fish–Hofer barrier on horocycle flow in $[-1, 1] \times \Sigma(2, 3, 11)$):** Checked against `2405.01106`; the properness step requires a second turning curve, and $\int_0^1 T_{\min}(t)\,dt \sim \int_0^1 t^{-1/2}\,dt < \infty$; abandoned.
- **Discarded approach 3 (partial finiteness for $b_2^+(X) = 0$ and tame-only bound):** Briefly inspected `1111.3324` and `1005.2260` for partial finiteness via monopole Floer homology, and tame perturbations for $c_1^{\mathrm{tame}}$; superseded once the full compatible counterexample on $T^4 \setminus D$ emerged.
- **Discarded sub-step 4 (compactly supported primitive $\beta \in \Omega^1_c(T^4 \setminus D)$):** Obstructed by Serre duality against holomorphic functions on $T^4 \setminus D$. Replaced by solving for $\beta$ globally on $T^4$ with $h_1 = h_2 = 0$ on $\nu_{1/10}(D)$, modifying $\beta$ by $-d(\chi u) - d^c(\chi v)$ near $(0, 0)$ so $\tilde\beta \equiv 0$ on $D_{1/40} \times D_{1/40}$ while keeping $Q(\alpha_i, d\tilde\beta) = h_i$ (so $J_\varepsilon \equiv J_0$ on $\nu_{1/10}(D)$), and applying a two-step relative Moser isotopy preserving $D$.
- **Discarded sub-step 5 (compactness-based $\delta \to 0$ limit):** Initially considered Gromov–Taubes / Bishop compactness as $\delta \to 0$. Replaced by a completely elementary, single-$\delta$ logarithmic cutoff estimate (using $\log r(z_1) + \log r(z_2)$), pigeonhole over $K$ disjoint shells $A_j = \{-4^j \le \psi \le -4^j/2\}$, and Brouwer degree for compactly supported integral representatives $\tilde\alpha_1, \tilde\alpha_2$.
- **Working proof (full solution, negative answer):** Combined (i) the explicit $\omega$-compatible almost complex structure $J$ for a perturbed form $\omega_\varepsilon = \omega_0 + \varepsilon d\tilde\beta$ on $T^4$ giving $v^*\alpha_i = (\varepsilon h_i / \rho_\varepsilon)\, v^*\omega_\varepsilon$ and $J_\varepsilon = J_0$ near $D$, (ii) the asymmetric two-ball moat $(h_1, h_2)$ with $r_2$ shrinking like $L^{-1/2}$ so $S_2 r_2^2 \sim r_2^{-2}$ defeats the mean-zero constraint and the negative contribution $\frac{4}{3} M_1 L$, (iii) a self-contained monotonicity lemma centered at an immersed point (found by connectedness, with no unique continuation), (iv) the smoothed product $(X, \lambda)$ of two once-punctured tori with backward Liouville flow $\Phi = \phi_{-Z_E}^{\log 2} \times \phi_{-Z_E}^{\log 2}$ embedding $(T^4 \setminus D, \frac{1}{2}\omega_0)$ into $(E \setminus \overline{D_{1/4}})^2 \subset \mathrm{int}(X)$, and (v) a smooth global $1$-form $\widehat{\lambda}$ on $\overline{X'}$ avoiding cutting along $Y'$ in the Stokes energy bound.
- Initial scratch SymPy checks verified the quaternion/matrix identities and $\beta$ formulas; a missing 6th argument in a helper call for $\tilde\alpha_2$ left $d\theta_1, d\theta_2$ to be completed in `verify.py`.

## 2026-12-24T01:04Z–01:12Z — Citation, numbering, and follow-up prior-art checks

- Inspected `0901.0854v3` preamble and Appendix A (Albers–Bramham–Wendl): confirmed the `Thm` counter is shared globally with `Cor` (not reset by section), so the Appendix A relative nondegeneracy theorem is **Theorem 13** in arXiv:0901.0854v3 (not Theorem A.1). Verified the Reeb vector field and nondegeneracy definitions (covering simple and multiply covered orbits).
- Verified exact arXiv LaTeX numbering for all cited items:
  - `2201.03143v3`: Definitions 2.1, 2.4, 8.1; Theorem 6.1 (only arXiv v3 TeX inspected; published PNAS numbering differs).
  - `2512.05523v1`: Section 5.3.
  - `2605.12958v1`: Definition 3.5, Remark 3.11.
  - `2606.28316v2`: Section 4.5, Questions 4.15 and 4.16.
  - `2608.19042v2`: Theorems C and D, Corollary 1.4, Section 3.3, Proposition 3.16, Remark 3.17.
- Crossref metadata and `filter=updates:` checks (2026-12-24T01:08Z):
  - `10.1073/pnas.2203090119`: PNAS 119(35), e2203090119, published 2022-08-22, 0 updates.
  - `10.2140/agt.2010.10.697`: Algebr. Geom. Topol. 10(2), 697–737, published 2010-03-19, 0 updates.
- Follow-up searches (2026-12-24T01:08Z): Palomar `recent.json` (HTTP 200, 657,547 bytes, 0 matches for `symplectic|hutchings|beiner|hypersymplectic|liouville`); 8 additional arXiv queries (covering hypersymplectic/holomorphic, no closed holomorphic curves on a torus, almost Kähler, alternative ECH capacities, and `2608.19042` / `2201.03143`); `arxiv.org/list/math.SG/recent` (36 listings); and web searches on `T^4` compatible almost complex structures, Donaldson's two-forms paper, and Gromov symplectic width. No prior proof of $c_1 = +\infty$ for a four-dimensional Liouville domain or for $(T^4, \omega_0)$ was found.

## 2026-12-24T01:15Z–01:26:30Z — Writing and exact verification

- Wrote `proof.md`, `verify.py`, `README.md`, `issue_draft.md`, and `log.md`.
- Ran `verify.py` (Python 3.13.18, SymPy 1.14.0) from a clean temporary directory containing only `verify.py`, single-threaded, under all four modes:
  - `python3 -W error -I -B verify.py`
  - `python3 -W error -I -B -O verify.py`
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`
- All four runs exited 0 and were byte-identical (`cmp` succeeded on all pairs); output saved to `check_output.txt` (`ALL CHECKS PASSED (1119 exact checks)`).
- Key verified exact values: `1979/630 < pi < 22/7`; `u(1/5) - u(1/4) = 9/800`; `u(1/4) - 1/(4 pi) > 17/352`; `eta_0 = pi/100000`; sample certified moat radii `L=1: r2=1/524288`, `L=10: r2=1/2097152`, `L=1000: r2=1/16777216`; Lipschitz bound `C_J = 820/1521 < 1`; monotonicity area coefficient `1224/3125 > 1/4`; single-mode Nijenhuis norm squared `(8/1000 * pi^3)^2` at `x1 = 0`; `d(theta_i) = alpha_i - tilde_alpha_i` (`i = 1, 2`); intersection form `H (+) H` of signature `(2, 2)`.
- Polished minor notation and precision points in `proof.md` (`D_a` for `a in (0, 1/2]`, renaming scalar `sigma_t` to `sigma(omega_t)` and local `tilde x, tilde y` to `hat x, hat y` in Lemma 4, using the local Euclidean ball `B_{g_0}(p_j, 3 r_j)` in Section 8.2 so Proposition 1 does not depend on Lemma 2, and tightening `S_* \cap v^{-1}(v(z_*))` and `y_ell(T, .)^* lambda'_{Y'}`).

## 2026-12-24T01:30:19Z — Final collision re-check and package checks

- Re-checked `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`: updated to `content-length: 14908764`, `last-modified: Thu, 24 Dec 2026 01:19:18 GMT`, `etag: "6b2c7316-e37d5c"`. Downloaded and scanned: 0 matches for `PC-1595` / `PC-001595`, `2201.03143`, `2605.12958`, `2606.28316`, `2608.19042`, `2512.05523`, `hutchings`, and `beiner`.
- Re-ran read-only GitHub issue searches on `OpenRSI-Foundation/physics-commons` (`--state all`): `"PC-1595" OR "PC-001595"` returned only the unrelated issue 5736; `"2201.03143" OR "2608.19042" OR "alternative ECH" OR "Hutchings"` returned 0 hits.
- Checked `issue_draft.md` formatting (`Result:` body 943 characters / 943 UTF-8 bytes, 4 required metadata placeholders, 2 unchecked consent boxes), `proof.md` math-delimiter balance, and `verify.py` AST (0 `assert` statements, 0 float literals, 0 `evalf` calls).
