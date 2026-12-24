# Work Log — PC-14547

All timestamps are in UTC. Problem: PC-14547 (PC-014547), "Nonlinear L² vorticity instability under Arnold's positive criterion", https://openrsi.foundation/openrsi-physics/#commons/p/PC-14547 (status: open, verification: expert, no official checking program).

## 2026-12-24T03:22Z–03:25Z — Problem intake and initial collision / prior-art checks

- Read the authoritative problem statement for PC-14547 (unforced 2D incompressible Euler on a smooth bounded simply connected planar domain, smooth steady state with $\psi_*|_{\partial\Omega} = 0$, $\omega_* = \Delta \psi_*$, $\nabla \omega_* = M \nabla \psi_*$, $0 < c \le M(x) \le C < \infty$, no global $\omega_* = F(\psi_*)$ required; asks whether nonlinear Lyapunov instability in $L^2(\Omega)$ vorticity can occur from smooth initial data with arbitrarily small $L^2$ norm and uniformly bounded $L^\infty$ norm). Confirmed distinctness from PC-13661 ($L^\infty$ stability, Question 1.8 of arXiv:2604.12962v2).
- `2026-12-24T03:23:23Z` — Read-only GitHub issue metadata searches on `OpenRSI-Foundation/physics-commons` (`--state all --limit 100`, no issue bodies opened):
  - `"PC-14547" OR "PC-014547"`: 0 hits.
  - `"2604.12962"`: 1 hit, issue 6241 (OPEN, PC-13661, 2026-12-24T02:15:53Z; distinct problem, left unopened).
  - `Arnold vorticity Euler`: 1 hit, issue 5791 (OPEN, 3D Euler helicity, unrelated; left unopened).
  - `"flexibility of 2D Euler"`: 2 hits, issue 5870 (OPEN, PC-13657, 2026-12-23T19:46:44Z) and issue 6241 (OPEN, PC-13661); both left unopened.
- `2026-12-24T03:23:23Z` — Live HEAD check of https://openrsi.foundation/openrsi-physics/data/commons_contributions.json returned HTTP 200 (`etag: "6b2c7312-e37d5c"`, 14,908,764 bytes, `last-modified: Thu, 24 Dec 2026 01:19:14 GMT`, 3,319 solutions). Regex `\bPC-0*14547\b`: 0 hits. (One accepted entry mentioning `2604.12962` was issue 3365 for PC-10037, grade B, 2026-12-19; left unopened.)
- `2026-12-24T03:23:23Z` — Scanned AIRR index snapshot (2026-12-23T23:42:51Z, 2,942 entries): 0 hits for `2604.12962`, `PC-0*14547`, `flexibility of 2D Euler`, `Elgindi`, or `Arnold` combined with `Euler`/`vorticity`/`Casimir`.
- `2026-12-24T03:23:23Z`–`03:24:07Z` — MathPreprints: scanned 2026-12-23T23:42:52Z snapshot (423 paper IDs, 0 keyword hits); fetched live https://mathpreprints.org/sitemap.xml (HTTP 200, 434 URLs: 425 paper IDs and 9 non-ID pages); fetched the 2 new paper IDs (`DZRNS.CQTFG` and `ZQKPK.GLXHJ`, both HTTP 200, Hubbard doping energy in 2D/3D, unrelated).
- `2026-12-24T03:24:07Z` — Palomar registry: fetched `recent.json` (HTTP 200, 685,219 bytes, 0 hits) and queried `api/v1/results?trust=all&q=...` (without `limit`) for `2604.12962`, `PC-14547`, `Arnold Euler`, `Arnold vorticity`, `Elgindi Euler`, and `Euler steady states`: 0 entries for each.
- `2026-12-24T03:24:07Z`–`03:25:05Z` — Zenodo: `"2604.12962"` (0), `"PC-14547"` (0), `Arnold AND "2D Euler" AND stability` (0), `Elgindi AND Euler AND "steady states"` (1 hit, record 23515000, 2024-01-30, finite Fourier rigidity, unrelated), `Arnold AND Euler AND vorticity` (11 hits; all 11 titles checked, none relevant).
- `2026-12-24T03:24:07Z`–`03:25:05Z` — LeftToSolve API: broad queries `2604.12962` (77, top 5 unrelated), `PC-14547` (82, top 5 unrelated), `Arnold vorticity` (69, top 5 unrelated), `flexibility of 2D Euler` (3,995, top 5 unrelated); exact `q=12962` (0) and `q=Elgindi` (0).
- `2026-12-24T03:23Z`–`03:30Z` — Hexagon and aiXiv (respecting `robots.txt`; no `/search` or gated API endpoints accessed): inspected 2026-12-23 sitemap snapshots (aiXiv 19,344 URLs; Hexagon 2612-0 4,919 URLs and 2612-1 1,725 URLs; numeric IDs only, 0 slug hits) and ran site-restricted web searches: 0 hits for `2604.12962` or PC-14547 (only unrelated Hexagon entry `2610.00314v1` by Pappalettera and Sorella).
- `2026-12-24T03:24:07Z` — Live OpenAlex and Semantic Scholar API queries both returned HTTP 429 (not bypassed). Inspected a 2026-12-23T16:28:06Z OpenAlex snapshot for work `W7154495567` (arXiv:2604.12962; `cb_sum=12`, 11 citing works in 2026: `2611.20860`, `10.1007/s00021-026-01070-1`, `2611.09444`, `2610.40334`, `2610.20540`, `2610.08679`, `2610.06309`, `2609.30664`, `2609.17962`, `2608.25859`, `2607.07541`); none resolves PC-14547.
- `2026-12-24T03:24:07Z`–`03:25:05Z` — Crossref 2026 searches for the title (top 5 unrelated), `Arnold stability 2D Euler vorticity 2026` (top 5 unrelated), and `query.author=Elgindi` (12 results; noted `10.1137/25m1807137` and `10.1215/00127094-2025-0087`).
- `2026-12-24T03:23Z`–`03:48Z` — General web literature searches covering `2604.12962`, `PC-14547`, Arnold/Fjørtoft stability, multi-valued/Reeb-graph/dumbbell/coadjoint-orbit local minimizers, McIntyre--Shepherd (1987), Burton (2005), Cabré--Chanillo (1998), De Regibus--Grossi--Mukherjee (2021), Izosimov--Khesin (2017), Gallay--Šverák (2024), Guodong Wang (2024--2026), Yupei Huang (2026), and Shnirelman. No prior resolution or scoop found.

## 2026-12-24T03:23Z–04:01Z — Primary source inspection and DOI verification

All arXiv requests used only `/abs`, `/html`, or `/pdf` and were paced at least 16 s apart (respecting `robots.txt` `Crawl-delay: 15`).

- Read arXiv:2604.12962v2 (Elgindi and Huang, *On the flexibility of 2D Euler steady states*, v1 14 Apr 2026, v2 10 May 2026, 32 pp., unrefereed), https://arxiv.org/abs/2604.12962 (used PDF as authoritative for page and equation numbering, since the HTML rendering renumbers equations). Noted minor discrepancies in the preprint (not relied upon): Lemma 2.17 (p. 16) omits the additive constant $+1/(4(1-q^2))$ from the $k = 0$ Fourier term; Proposition 2.18 (p. 17) writes $D^2\psi_q(0)$ with denominator $4(1-q^2)$ instead of $2(1-q^2)$ and states the Morse property for a.e. $q \in (\sqrt{2}-1, 1)$; Propositions 2.21--2.22 (pp. 20--21) omit the factor $1/2$ on $\int M^{-1}\tilde\omega^2$, assume Morse, and use boundedness of $\nabla(1/M)$ implicitly.
- Opened and read arXiv abstracts (all distinct from PC-14547, no scoop): `2611.09444v2` (Enciso--Fernández--Nualart, annular domains), `2611.20860` (MHS exterior domain), `2608.25859` (Huang--Xie--Zhang, infinite channel), `2610.08679` (Roulley, vortex patches), `2610.20540` (He--Huang--Yang, inviscid limit), `2612.33924` (Wang--Zhu--Zuo, first Laplacian eigenstates on $\mathbb{T}^2$), `2410.18946` (Drivas--Nualart), and `1702.01843v2` (Izosimov--Khesin).
- Opened and checked arXiv PDFs (publisher PDFs were not opened) and verified Crossref metadata plus `filter=updates:` (all returned 0 updates; an initial burst of 4 unspaced Crossref queries hit HTTP 429 and succeeded after spacing 2--4 s; an initially guessed DOI `10.1093/imrn/rnw216` resolved to an unrelated paper and was replaced after author/title lookup with `10.1093/imrn/rnw230`):
  - `1511.05623v1` (Izosimov and Khesin, 2015), DOI `10.1093/imrn/rnw230` (*Int. Math. Res. Not.*, online 2016-12-23, `rnw230`, updates: 0). Verified Section 2.3 and Appendix B on measured Reeb graphs and generalized enstrophies.
  - `2004.11330v1` (De Regibus, Grossi, and Mukherjee, 2020), DOI `10.1007/s00526-020-01903-5` (*Calc. Var. PDE* 60(1), article 25, 2021, updates: 0). Verified Theorems 1.1 and 1.2 (p. 2) and exact arXiv title (*Uniqueness of the critical point for semi-stable solution in $\mathbb{R}^2$*).
  - `2408.14662v2` (Elgindi, Huang, Said, and Xie, 2026), DOI `10.1215/00127094-2025-0087` (*Duke Math. J.* 175(16), 3069--3103, 2026, updates: 0). Verified Theorem 1.1 verbatim (p. 4).
  - `2110.13739` (Gallay and Šverák, 2021), DOI `10.2140/apde.2024.17.681` (*Anal. PDE* 17(2), 681--722, 2024, updates: 0). Checked for overlap (none; not cited in `proof.md`).
- Also checked Crossref metadata (`updates=0`, full PDFs not opened, therefore not cited as references in `proof.md`): `10.1007/s000290050022`, `10.1017/s0022112087002209` (abstract read via Crossref), `10.1007/s00205-004-0339-0`, `10.1007/bf00281558`, `10.17323/1609-4514-2017-17-4-699-716`.

## 2026-12-24T03:30Z–04:12Z — Approaches explored and proof development

- **Attempts toward a full "yes" (instability) answer (not achieved):**
  - Linear or algebraic instability is impossible because the quadratic Arnold functional is strictly coercive in $L^2$ and conserved by the linearized flow.
  - Nearby traveling/rotating-wave drift (analogous to `2612.33924` on $\mathbb{T}^2$) fails on bounded simply connected domains: only disks have continuous Euclidean symmetry, and disks are convex hence globally $L^2$-stable.
  - Single-dipole crossing, monopole injection, and stagnant-hole dam heuristics: in a strictly positive vorticity gradient ($c > 0$), a dipole of radius $\varepsilon$ and amplitude $K$ deflects before crossing at $O(1)$ distance; a single monopole carries only $O(\varepsilon^2)$ area; the singular patch $\omega_* = 1 - \mathbf{1}_{D_1}$ violates $M \le C$ and $\omega_* > 0$. Controlling $O(1)$ cross-streamline transport of $O(1)$ area for actual 2D Euler over $T \gg \varepsilon^{-1}$ remained out of reach.
- **Attempts toward a full "no" (stability) answer (not achieved):**
  - Energy plus generalized Reeb-graph Casimirs (and all smooth Hamiltonian coadjoint-orbit invariants): ruled out rigorously by constructing the geometric-siphon/ballast escape in Theorem 4.
  - Global $L^2_t$ inviscid damping: obstructed for $L^2$-small data by coherent vortices/cat's eyes and possible neutral modes.
- **Technical refinements during proof design:**
  - Replaced De Giorgi--Nash--Moser / Stampacchia for $\omega_* > 0$ in Theorem 1 with an elementary Newtonian-potential plus Poincaré argument on nested regular sublevel sets $U_k \setminus K$.
  - Replaced a $\gamma$-dependent relative isoperimetric inequality on $Q_1^\gamma$ in Theorem 5(3) with the standard $\mathbb{R}^2$ isoperimetric inequality ($1/(4\pi)$) plus a ring-crossing argument on $R_Q^\gamma$ (using intrinsic arc-length Lipschitzness of $\omega_*$ so convexity of $\Omega$ is not needed).
  - Restricted the $W^{s,p}$ ($0 < s < 1$, $sp > 1$) local-minimality proof to collared states because $|\nabla \omega_*| \to 0$ near saddles degrades the flow-chart constants as $\gamma \to 0$; proved $W^{1,p}$ ($p > 1$) and $C^\alpha$ ($\alpha \in (0, 1]$) for all (including collarless) states with finite critical sets.
  - Decided on an honest `partial result` claim consisting of Theorems 1--6, with zero dependence on the unrefereed preprint arXiv:2604.12962v2.

## 2026-12-24T04:05Z–04:41Z — Drafting and proofreading `proof.md` and `verify.py`

- Wrote `proof.md` (Sections 1--8: Theorems 1--6, Lemmas 3.1, 4.1, 5.1, 5.2, 6.2, 7.1, Definitions 3.2 and 6.1, Remarks 4.2, 5.3, 6.3, 7.2, open questions, and references [1]--[4]).
- Proofreading refinements applied: defined $\|v\|_{W^{1,p}(\Omega)}$ in Section 1.1; clarified slope domain of $f$ in Section 1.2; replaced the small ball near $p_2$ in Theorem 2 Claim (iv) by a rotated open rectangle $Q_r$ requiring only continuity of $X_\theta$ in $\theta$; renamed $C_p$ to $D_p$ in Theorem 4(2) to avoid colliding with $C_k$; restricted $j \in \{t_{\mathrm{in}}, \dots, m\}$, set $s_0 < s_1$, defined $S_j$, and noted the $H_0 = \rho_0$ support at $t = 1$ in Theorem 4(3); used $C^0(\Sigma_{\mathcal{T}})$ and renamed $K_1, K_2$ to $B_1, B_2$ in Theorem 5; clarified the collarless $L^\infty$ hypothesis $\|\omega_0 - \omega_*\|_{L^\infty} \le M_0 \varepsilon^\nu$; unified the collared ($\delta = d_q/4$) and collarless ($\delta = 0$) Banach contraction in Theorem 6 and renamed the $C^2$ difference to $d$.
- Wrote standalone offline `verify.py` covering Theorems 1--6, including an explicit 3-level, 4-leaf crossing merge tree with piecewise-linearity checks at quarter/mid/three-quarter points, telescoping, Bregman coercivity, discrete transport identity, identical-lobe permutation (`B` and `C`), nonzero gap between `A` and `B`, Neumann-oval closed forms and negative check at $q = 2/5 < \sqrt{2} - 1$, and 128-bit `python-flint` `arb` certified bounds for all transcendental inequalities (including $0 < 4 e^{-2} < 1$ and $|g''| < 3$ at $u_\pm = 3 \pm \sqrt{3}$).

## 2026-12-24T04:41Z–04:45Z — Verification and final collision check

- `2026-12-24T04:41:53Z` — Equation-tag, cross-reference, and LaTeX math compilation check on `proof.md`: 33 unique equation tags (`1.1`--`7.3`), 0 duplicate tags, 0 missing referenced tags. Extracted 128 display math blocks and 3,605 inline math spans and compiled with `pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026)` (`-interaction=nonstopmode -halt-on-error`, packages `amsmath, amssymb, amsthm, mathtools`): succeeded with 0 errors and 0 warnings (67 pages, 404,063 bytes).
- `2026-12-24T04:41:53Z`–`04:44:28Z` — Ran four clean-directory replays of `verify.py` (Python 3.13.18, SymPy 1.14.0, `python-flint` 0.9.0, single-threaded, `ulimit -v 1572864`):
  - `python3 -W error -I -B verify.py`
  - `python3 -W error -I -B -O verify.py`
  - `PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py`
  - `PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py`
  All four exited 0 with 0 bytes on stderr and produced byte-identical stdout (659 bytes, 14 lines, sha256 `765ea1de12d7f408f164e5c289f59f731fd4cf1a61c414cd4f64d746f664d27b`), saved to `check_output.txt`: `ALL CHECKS PASSED (3956 checks)`.
- `2026-12-24T04:43:41Z`–`04:44:11Z` — Final live collision check:
  - `gh issue list -R OpenRSI-Foundation/physics-commons --state all --limit 100 --search '"PC-14547" OR "PC-014547"'`: 0 hits (`[]`).
  - https://openrsi.foundation/openrsi-physics/data/commons_contributions.json had updated (`last-modified: Thu, 24 Dec 2026 04:12:57 GMT`, `etag: "6b2c9bc9-ec225d"`, 15,475,293 bytes, sha256 `6da392da68f703145721ca5a36793b6b7435daaa65dec2b23e659c243908c267`, 3,356 solutions). Downloaded and checked: 0 hits for `\bPC-0*14547\b`; only the same prior issue 3365 (PC-10037, grade B, 2026-12-19, metadata only, unopened) referenced `2604.12962`.
  - Note: OpenAlex and Semantic Scholar were not re-queried prior to 05:28 UTC because of the earlier HTTP 429 rate limit.
- Wrote `README.md`, `issue_draft.md`, and `log.md`.
