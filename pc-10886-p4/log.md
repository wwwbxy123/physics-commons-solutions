# Work Log — PC-10886 (3D Ising Block P4)

All timestamps are UTC on 2026-12-26. All paths are relative to the release directory.

## 2026-12-26T06:38Z–07:15Z — Prior-art sweep and target selection

Screened the six open/deferred 3D Ising collection blocks P4, P1, B1, B2, B4 (PC-10886) and C2 (PC-12300) against accepted Physics Commons solutions and public preprint/literature registries (no unaccepted or pending competing issues were opened):

- **Physics Commons accepted-solution snapshots & live block pages:** Checked snapshots at `05:12:56Z` (4,811 accepted) and `06:30:45Z` (4,825 accepted); 8 accepted solutions on PC-10886 (`#4312`, `#4746`, `#4747`, `#4763`, `#4769`, `#4785`, `#5089`, `#6652`) and 0 on PC-12300. Live block pages for P1, P4, B1, B2, B4, C2 all returned HTTP 200; only P4 had an accepted result (`#4763`, Grade C, 2026-12-22, listed contributor Huai-Ming Yu; pinned `proof.md` also names Qingyun Qian; local-observable rank bounds, unrelated to anomalous-decay exponents).
- **AIRR:** Searched 3,139 indexed entries for `ising`, `10886`, `12300`, `wilson-fisher`; no overlap with an explicit lattice lower bound on $\eta$.
- **Palomar:** Queried `recent.json` (200 entries, HTTP 200) and 10 full-registry queries (`trust=all`, including `Ising` [14], `Ising 3D` [6], `Ising scaling limit` [4], `Ising interface` [1], `Wilson-Fisher` [1], and 5 zero-hit queries); no overlap.
- **MathPreprints:** Diffed live `sitemap.xml` (578 URLs) against cached baseline; inspected all new paper IDs (including `BXBWR.GTRCV`, `KSXMW.XGSVC`, `LSQHQ.RCZLB`, `QFTLP.QGQFJ`, `ZSHRH.NTVLK`) and author slugs; no overlap.
- **Hexagon (`hexagonmath.org`):** Checked `robots.txt`, `sitemap.xml` (through `2612.08221v1`), web search, and public `/abs/` and PDF pages only (never `/search` or `/api/papers`). Verified latest versions of `2612.01421v1` (Huang), `2612.02172v1` and `2612.03251v1` (Chang–Liu–Ma–Xu), `2612.02303v2` (Wang), `2612.02399v2` (Huang), and `2612.02410v2` (Hübner). All report qualitative strict decay with no explicit numerical exponent (Wang p. 45 and Hübner p. 2 state this explicitly).
- **aiXiv (`aixiv.online`):** Checked `sitemap.xml` (20,337 URLs) and web search only (never `/search` or `/api/papers`); no overlap.
- **LeftToSolve:** Checked `open_review.json` and web search; no overlap.
- **Zenodo REST API (initial timeouts) & DataCite fallback:** Initial explicit-`AND` queries to `zenodo.org/api/records` hit read timeouts (8 queries at 20 s, 1 at 12 s, 1 at 15 s; no HTTP 403/429, not bypassed). Covered Zenodo via DataCite's DOI API (`api.datacite.org/dois`, `prefix:10.5281`, explicit `AND`), including author/topic queries and `strict` (6), `explicit` (0), `quantitative` (0) (one combined `OR` query returned HTTP 500 and was rerun as three single-term HTTP 200 queries), `power/isotherm/susceptibility` (8), and direct DOI checks (`25534725`, `25517957`, `25110240`). Found Shmalo `10.5281/zenodo.25190341` (v3, 14 Dec 2026, qualitative) and `10.5281/zenodo.25604724` (24 Dec 2026, conditional $\eta > 1/400$, and $> 0.033$ with at most one scalar below 3, assuming a conformally covariant scaling limit with positive conformal-block expansion plus the one-bubble inequality).
- **arXiv (via DataCite `prefix:10.48550`, INSPIRE-HEP, and web search):** Inspected 24 hits (2026-11-20 through 2026-12-26) plus direct DOI checks (`2611.16943`, `2612.15298`, `2612.27540`, `2612.29505`, `2612.37258`, `2612.38610`) and `arXiv:2612.27027v2` (Li–Mei–Xia, scaling relations without an explicit $\eta_0$).
- **INSPIRE-HEP:** 7 queries (recent 3D Ising, interfaces, $\varepsilon$-expansion/FRG, scaling limits, papers citing `2411.15300` after 2026-12-10); no overlap.
- **OpenAlex:** Initial query returned HTTP 429 and was stopped immediately (not bypassed). After cooldown, 3 queries returned HTTP 200 (`three-dimensional Ising anomalous dimension`: 366, top 15 checked; `Ising 3D lower bound eta`: 26, top 10 checked; `three-dimensional Ising tilted interface Gaussian`: 80, top 10 checked); no overlap.

**Decision:** Selected **P4** (PC-10886, `partial result`): prove an explicit numerical anomalous-decay exponent $\eta_0 = 10^{-11}$ and explicit constants for the isotropic nearest-neighbour Ising ferromagnet on $\mathbb{Z}^3$, plus explicit correlation-length, critical-isotherm, and block-spin large-deviation bounds, with zero unrefereed-preprint premises. Rejected P1 (anti-tuning and 3-quantity/3-digit rule infeasible without unverified resummation), B1/B2/B4 (claimed in unrefereed Dec 2026 preprints; reproducing self-containedly infeasible), and C2 (pinned-box Dirichlet BC requires boundary fermionic RG outside the scope of `arXiv:2611.16943v2`). Omitted an optional FK one-arm exponent corollary to keep external premises limited strictly to [DCT16] and [ADCS15].

## 2026-12-26T07:15Z–08:15Z — Primary-source checks, design, and certificate generation

- **Primary PDFs & Crossref `filter=updates:`:** Directly inspected PDF pages of [DCT16] (`arXiv:1502.03050v3`, noting 2018 Correction `10.1007/s00220-018-3118-8`), [ADCS15] (`arXiv:1311.1937v3`, noting eq. (1.16) has a factor-of-2 discrepancy and is not used), [CDE+25] (`arXiv:2411.15300v2`), [FFS92] (8 Feb 2012 online edition, Section 14.1.6, eq. (14.76), pp. 312–313), [Hua26a], [Hua26b], [Shm26a], [Shm26b], [Wan26], [Hub26], [CLMX26a], [CLMX26b], [LMX26], and [PC4763] pinned `proof.md`. Verified Crossref metadata and zero updates/retractions for the 12 unopened classic bibliographic references (`[Gri67a]`, `[Gri67b]`, `[LML72]`, `[Leb74]`, `[New75]`, `[FSS76]`, `[MMS77]`, `[Sim80]`, `[Lie80]`, `[Sok81]`, `[Aiz82]`, `[ABF87]`); all of their results used in the proof are re-proved directly.
- **Abandoned / superseded proof variants:**
  - Direct 4D box-sum enclosure for the 6D bubble denominator (0th-order $36 \times 36$ grid gave too loose a bound); replaced by an anisotropic-Gaussian majorant with exact 1D reduction $I_{\mathrm{aniso}}$.
  - Isotropic-only Gaussian majorant (needed too many narrow Gaussians along $I_1, I_3$); replaced by anisotropic $(a_x, a_r, z)$ Gaussians.
  - Three-wedge split and endcap cutoffs (dropped in favour of the simpler two-shell, four-wedge, no-endcap Plummer probe, which clears $\eta_0 = 10^{-11}$ with margin).
  - Shifted Fourier transform for face-diagonal slices (dropped in favour of direct $G_\beta \in \ell^1$ Hankel-moment proof of concavity of $1/F_\beta(p+q, p-q, p_3)$ in $2(1 - \cos q)$).
  - Short-distance cutoff $\rho_0 = 10^{-10}$ for the bubble denominator (gave `den_short` $\approx 89$); lowered Lemma 4.5's $\rho_{\mathrm{bub}}$ to $10^{-16}$ with $P_G = 10^{26}$, $M_0 = 10^{42}$, $L_0 = 10^{100}$ (giving `den_short` $\approx 3.58 \times 10^{-4}$ while keeping $\rho_0 = 10^{-10}$ for the capped $g_4$ kernel).
- **Certificate generation (`gauss_cert.json`):** Used an exploratory HiGHS linear program (`scipy.optimize.linprog`, 2.5% slack, additive $g_4$ margin $6/10000$) to obtain a candidate majorant, rounded to exact positive integers with `scale = 10000000` over 127 exact rational basis triples $(a_x, a_r, z)$ (closed under $z \mapsto -z$; `c12`: 73, `c14`: 61, `c13`: 80, `c24`: 53 nonzeros; zero floats). The LP is purely exploratory; `verify.py` certifies pointwise majorization $f_S \le F_S$ on all of $\Omega$ independently in `arb`.
- **Verifier debugging:**
  - Replaced naive Horner interval bound on $\psi_3'$ by exact `Fraction` factorizations in $v = u(1 - u) \in [0, 1/4]$ (plus 2048-subinterval box checks).
  - Replaced 0th-order $h_{\mathrm{rim}}$ enclosure by exact piecewise-linear secant/tangent bounds on 80 $t$-intervals over $[-500, 500]$ with caching, cutting adaptive fallback sharply.
  - Replaced exact-equality `arb` checks on $\varepsilon_{50}, \varepsilon_{200}$ with exact `Fraction` checks.

## 2026-12-26T08:21Z–09:12Z — Pre-freeze Zenodo retry, audit fixes, and verification

- **Polite Zenodo retry & latest Physics Commons snapshot:**
  - Checked updated Physics Commons snapshot (`08:03:45Z`, 4,825 accepted solutions): same 8 accepted solutions on PC-10886.
  - Retried `zenodo.org/api/records` with 5 explicit-`AND` queries (all HTTP 200):
    1. `Ising AND "anomalous dimension" AND ("three-dimensional" OR "3D")` — 6 hits (only relevant: `25604724`, already cited).
    2. `Ising AND "strict" AND ("decay" OR "bubble") AND ("three dimensions" OR "three-dimensional" OR "3D")` — 8 hits (`25190341` already cited; inspected `25496546` [Shmalo, conditional crossing certificates for scalar dimension $< 3/2$ or $< 6/5$] and `25650748` [Rudd, unrelated finite-graph/planar Ising chapters]).
    3. `Ising AND "one-bubble" AND ("three dimensions" OR "three-dimensional" OR "3D")` — 2 hits (`25604724`, `25190341`).
    4. `Ising AND "critical isotherm" AND ("three-dimensional" OR "3D" OR "three dimensions")` — 3 hits (inspected `25549398`, Goel, $\beta_{\mathrm{mag}} = \Delta/(3 - E)$ conditional on CFT data; others unrelated).
    5. `Ising AND "lower bound" AND ("eta" OR "anomalous" OR "correlation length") AND ("three-dimensional" OR "three dimensions")` — 4 hits (`25190341` plus Kertész line / film stability / random bonds).
  - Ran targeted web search for the headline constants (`10^{-11}`, `100000000000/199999999999`, Ising bubble/anomalous dimension); 0 prior-art matches.
- **Line-by-line mathematical audit fixes applied to `verify.py` and `proof.md`:**
  - On the $4 \times 4$ torus sanity check (Part 1b), `kp in (1, 3)` satisfies exact equality $2 h_2 = h_0 + h_4$ because $C_4 \times C_4 \cong Q_4$ (so $F(\pi/2, \pi/2) = F(\pi, 0)$); changed to equality check within $10^{-20}$ for `kp in (1, 3)` and strict `>` for `kp in (0, 2)`.
  - Fixed a factor-of-2 typo in the intermediate Lemma 2.6(4) check (`9/(64 pi^3)` vs. `9/(128 pi^3)`): using $F_\beta(t, t, t) \ge (15/16)^2 f_\beta(4t)$ on $[0, 1/4]$ and $\sin x / x \ge 1 - x^2/6 \ge 125/128$ on $\lvert x \rvert \le 3/8$ gives $(125/128)^6 (15/16)^2 / (8\pi^3) > 1/500$.
  - Aligned Lemma 2.6(5) weighted Cauchy–Schwarz constant to $5 \cdot 500^2 \cdot (73 \cdot 6) = 547500000 \le 2 \times 10^9$.
  - Simplified Lemma 4.3 to $\delta_+(P) = \frac{51}{25}\delta_-(21 P)$ using concavity of $v \mapsto 2(1 - \cos\sqrt{v})$, and Lemma 4.5's $\widehat{\nu}_m - \widehat{\tilde{\nu}}_m$ bound to $1 - (\sin t / t)^4 \le q_j^2 / 6$.
  - Added exact `expm1` / cancellation-free computation of `den_cube_fac - 1 < 10^{-50}` (preventing `arb` ball overlap at 96–128 bits), set `shell_F_minus_mass = 7/2` (since $-2\nabla(U\chi_L)\cdot\nabla S \ge 0$), aligned `J_disc` with the factored 2D+1D Riemann-sum and $2/R$ equal-subinterval coupling bounds, tightened `S_arb` branch guards, added `with open(...)`, relaxed the 4 finite-graph/symmetry sanity tolerances from $10^{-25}$ to $10^{-20}$ so `--prec 96` also passes, and added 3 in-memory certificate negative controls (10/10 total).
  - Appended a trailing LF to `gauss_cert.json` (6,134 bytes, SHA-256 `5be542074a44a3383724d58fbc0b0a0184cd4f84783466cf9311dcaf40cc49a8`).
  - Re-checked [FFS92] pp. 312–313 and confirmed eq. (14.76) is the conjectured bound $-\bar{u}_4 \ge (\mathrm{const}/B_0)\chi^4$; cited it strictly in that context (Proposition 3.4).
  - Simplified the reciprocal-sum proof in Proposition 3.3 to a three-line elementary AM–GM argument using $e_1 \ge \sqrt{3}$ and $e_3 \le 3^{-3/2}$ at $e_2 = 1$.
- **Independent high-precision cross-checks (exploratory, 30–60 digits in `mpmath`):** Confirmed $I_{\mathrm{aniso}}$ against both the Schwinger-parameter $t$-integral and direct cylindrical $E_1$ integration, confirmed `I_aniso_upper(1,1,0,1,1,0) - pi^3 = +2.25362e-37 >= 0`, confirmed `h_rim_bounds_pt` encloses $h_{\mathrm{rim}, 500}$ and $h_{\mathrm{rim}}$ at 4 test points, confirmed `I_rim_200` exact $\approx 0.354873578789 < 0.35663949$ and 4-piece Ptolemy $\widetilde{J}_{\mathrm{ub}}$ against 3D Gauss–Legendre quadrature, confirmed `g_seg_seg`, and confirmed the four $S_1, S_2$ integrals.
- **Certified verifier results (`python3 -I -B verify.py`, `python-flint 0.9.0`, `prec=128`, 1 thread; also passed at `prec=96` and `prec=256`, with `prec=256` output byte-identical apart from the header line):**
  - `num_lo = [1.808241830 +/- 2.43e-10]`, `den_hi = [239.5875862 +/- 3.48e-8]` ($890 \times 115$ grid, 614,100 checks, 381 fallback cells, 1,103 subboxes, 2,481 unique $I_{\mathrm{aniso}}$ pairs).
  - `J_lb = [0.025413651 +/- 2.56e-11]`, `J_rim_hi = [0.018408953 +/- 4.59e-11]`, `J_shell_hi = [8.33087e-5 +/- 4.88e-11]`, `J_net_lo = [0.0069213893 +/- 2.27e-11]`.
  - `Q1 = [4.6417298e-9 +/- 2.81e-17]`, `Q2 = [3.2277178e-8 +/- 2.25e-16]`, `V1 = [5222.8992 +/- 3.83e-5]`, `V2 = [1061.6578 +/- 1.72e-5]`.
  - `LHS = [0.01384277865 +/- 4.67e-12]` vs. `RHS = [0.01216119283 +/- 2.32e-12]`, `LHS/RHS = [1.1382747 +/- 4.34e-8]`, `(LHS/RHS)^2 = [1.2956694 +/- 8.55e-9]`.
  - `Cm_raw = [828441.83 +/- 4.03e-3] < 10^6`, `c_LD_raw = [1.56250e-32 +/- 1.5e-41] > 10^-32`.
  - `10/10` built-in negative controls failed closed; `ALL CHECKS PASSED`.
  - 4 CLI tamper tests (float token in JSON, halved `c12`, missing certificate file, `--prec 64`) all failed closed with exit code 1.
  - All extracted LaTeX math across `proof.md`, `README.md`, `log.md`, and `issue_draft.md` (166 display and 3,550 inline expressions, 0 leftover `$`) compiled cleanly with `pdflatex` (0 errors, 0 warnings).

## 2026-12-26T10:25Z — Revision v2: Lemma 4.4 hypothesis and parser hardening

- **Proof fixes (`proof.md`):**
  - **Lemma 4.4:** Tightened the hypothesis from $21 P \le 10^{-2} R$ to $21 P \le 10^{-2} R_{\min}$ so that $L_W(P)$ remains strictly positive even when $R \gg R_{\min}$ (both callers, Lemma 4.5 and Lemma 6.2, and `verify.py` already satisfied $21 P \le 10^{-2} R_{\min}$). Noted in the proof that $21 P \le 10^{-2} R_{\min} < 10^{-2} R$ (so Lemma 4.3 applies) and $P / R_{\min} \le 1/2100$ (so $1 - (P/R_{\min})^2/12 > 0$, giving $0 < L_W(P)$). Checked all other occurrences of $R_{\min}$ across `proof.md`; no other statement has an $R$ vs. $R_{\min}$ mismatch. Theorems 1–2 and Corollary 1.1 are unchanged.
  - **Lemma 4.5:** Explicitly listed $21 \sqrt{3} P_G \le 10^{-2} R_{\min}$ and $\delta_-(21 \sqrt{3} P_G) < 1/10$ alongside $21 \Lambda \sqrt{3} P_G < 10^{36} < R/r$ before invoking Lemma 4.4, matching Lemma 6.2.
  - **Corollary 1.1 citation:** Added [DCT16, Section 2.3, Definition 2.4, p. 11] and the current weight $w(\mathbf{n})$ over unordered pairs $\{x, y\}$ (p. 12) alongside Section 2.2, item 3, p. 10 for the unordered-pair coupling convention (checked directly against `arXiv:1502.03050v3` pp. 11–12).
- **Verifier hardening (`verify.py`):**
  - Added `object_pairs_hook` (`_reject_dup_json_keys`) to `json.loads` in `parse_cert_bytes` to reject duplicate JSON object keys with `RuntimeError`.
  - Tightened `parse_frac_str` using ASCII digit checks (`isascii()` and `isdigit()`, no `re` import) to accept only strict canonical ASCII strings matching `^-?[0-9]+(/[0-9]+)?$` with positive denominator (rejecting whitespace, underscores, leading `+`, signed denominators, and non-ASCII digits).
  - Updated the `fourier_band` diagnostic message from `"21 P <= 10^{-2} R"` to `"21 P <= 10^{-2} R_min"`.
  - Loaded `gauss_cert.json` once in `main()` and passed the parsed certificate tuple (read-only) to both `check_coulomb_integrals` and `run_negative_controls`.
  - Aligned the comment above `b4_coeff` with the `proof.md` bound $1 + z_1^2 \le 1 + 2 y_1^2 + 2(3/R)^2 \le 2(1 + y_1^2)$.
  - Kept the 10/10 built-in negative controls and all printed output unchanged; `gauss_cert.json`, `check_output.txt`, `README.md`, and `issue_draft.md` remain byte-identical to v1.
- **Post-edit verification:**
  - Clean-directory isolated replays (`env -i`, empty `TMPDIR`, only `verify.py` and `gauss_cert.json`): `-I -B` and `-I -OO -B` at `prec=128` both exited 0 with empty stderr and output byte-identical to `check_output.txt`; `-I -B --prec 96` and `-I -B --prec 256` both exited 0 with empty stderr and output byte-identical to `check_output.txt` apart from line 1 (the header line).
  - Duplicate-key JSON and strict-fraction tamper tests (in-process and CLI, covering conflicting, malformed-first, same-value, and nested duplicate keys, plus whitespace, underscores, leading `+`, signed/zero denominators, and non-ASCII digits) all failed closed; single-read of `gauss_cert.json` confirmed.
  - All extracted LaTeX math across `proof.md`, `README.md`, `log.md`, and `issue_draft.md` compiled cleanly with `pdflatex` (0 errors, 0 warnings, 0 leftover `$`).
