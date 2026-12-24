# Work Log — PC-8801

Problem: PC-8801 — Electric-charge and baryon-number sum rules for ordinary-hadron quark fragmentation — https://openrsi.foundation/openrsi-physics/#commons/p/PC-8801
Claim: `partial result`.
All timestamps below are UTC on 2026-12-24. All file names are relative to this submission directory.

## Chronological Summary

- **2026-12-24T06:07Z — Problem intake.** Reviewed the problem specification, metadata (`high_energy` / `qcd-and-hadrons`, `mathematical_physics`, `conjecture`, `partially_resolved`, no milestones, no checking program), and submission requirements. Ran an initial environment version check (Python 3.13.18, `python-flint` 0.9.0, `SymPy` 1.14.0, `mpmath` 1.3.0, `NumPy` 2.5.5, `SciPy` 1.18.1).
- **2026-12-24T06:08Z–2026-12-24T06:34Z — Collision, registry, prior-art, and Crossref sweeps.**
  - Checked OpenRSI-Foundation/physics-commons GitHub issues (read-only via `gh`, all states) for `"PC-8801" OR "PC-008801"`, key arXiv identifiers (`2309.03346`, `2608.19708`, `2610.25607`, `2502.00733`, `2612.27339`), and phrase queries: zero matching or competing issues.
  - Checked the published Physics Commons contributions dataset (`https://openrsi.foundation/openrsi-physics/data/commons_contributions.json`, initial cached snapshot of 15,475,293 bytes, 3,356 solutions, 761 problems, sha256 `6da392da68f703145721ca5a36793b6b7435daaa65dec2b23e659c243908c267`; later re-downloaded live at 08:31Z below): zero hits.
  - Checked public registries: AIRR (2,980 entries), aiXiv sitemap (19,361 URLs; checked `aixiv.online/robots.txt`, which allows `/abs/` and disallows `/search`; inspected 17 newly added public `/abs/` pages; zero relevant hits), MathPreprints sitemap (447 locations / 432 paper IDs, incl. 9 new entries fetched and verified unrelated), Hexagon (sitemap metadata and web search only; did not query disallowed `/search` or `/api/papers`), Palomar Registry (`entries` and `recent.json`), Zenodo (with explicit `AND` queries), and LeftToSolve (7 queries, 30 items each scanned for exact IDs and keywords). All returned zero competing or scooping entries.
  - Semantic Scholar returned HTTP 429 on the first query and was skipped without retry/bypass. OpenAlex filtered-search endpoints were skipped due to known HTTP 429 rate limiting.
  - Queried INSPIRE-HEP for metadata, refereed status, DOIs, and citing papers of `2309.03346` (31/31 citers), `2608.19708` (5/5), `2610.25607` (1/1), `2502.00733` (4/4), `2612.27339` (0/0), `2609.13366` (9/9), `2407.12082` (22/22), and Brodsky and Weiss 1977 (INSPIRE record 119313; 1 citer since 2024: `2612.27339`; downloaded SLAC-PUB-1926 PDF via INSPIRE `/files`).
  - Checked SCOAP3 open-access records and publisher PDFs where available; for `2407.12082` the publisher file URL returned HTTP 403 and was not bypassed (the arXiv v1 PDF was read instead).
  - Between 2026-12-24T06:09:25Z and 2026-12-24T06:18:26Z, executed 27 sequential HTTP 200 GET requests to `arxiv.org` (`22` under `/pdf/` and `5` under `/abs/`), paced by 16 s to 86 s between requests in compliance with `arxiv.org/robots.txt` (`Crawl-delay: 15`; no requests to `/e-print`, `/src`, `/search`, `/api`, or `export.arxiv.org`).
  - Queried Crossref `filter=updates:` across 15 DOIs (covering all 14 cited journal and book-chapter DOIs, plus `10.1016/j.nuclphysb.2011.08.028`, which was inspected and not cited): all 15 returned `0` updates/corrections/retractions.
- **2026-12-24T06:35Z–2026-12-24T08:10Z — Primary-source reading, derivations, and exploratory checks.**
  - Read all 17 cited primary sources directly (recording exact publisher-vs-preprint PDF status and unrefereed-preprint status in `proof.md` Section 8).
  - Developed and proved all results in `proof.md` Sections 2–6: operator/defect decomposition under explicit `(H1)`–`(H6)`, species-dependent cutoff and decay invariance, valence-FF `C`-parity non-cancellation, literal-`delta_0` distributional DGLAP analysis, NNLO and N3LO (via reciprocity) `N = 1` anomalous-dimension vanishing plus direct `x`-space proof for `P_ns^(2)s`, Lévy-subordinator forward DGLAP invariance, sharp `mu -> infinity` vs. `z_min(mu) -> 0^+` transition `c_*`, scheme-transformation formulas and VFNS threshold continuity, Pauli-Gursey dichotomy for self-conjugate gauge representations, all-cloud `S_{N_f}` and `SU(2)_I` classification (including correlated spin-0 flavor-antisymmetric antidiquarks), sharp `N_c`-ality affine-lattice bounds with simultaneous-attainment witnesses, exact DLCQ and continuum timelike-Wilson-line `(1+1)`D massless `N_f`-flavor Schwinger-model solutions, and general Markov-renewal recursive cascades (including the polynomial witness, the left-right-symmetric AGS/Lund family with image `R`, and arithmetic-kernel oscillation counterexamples).
  - Exploratory symbolic/numerical checks used `SymPy` 1.14.0 and `mpmath` 1.3.0; all proof-critical checks were re-implemented cleanly in standalone `verify.py` using only exact rational arithmetic (`fractions.Fraction`) and certified `python-flint` (`arb`, `acb`) ball arithmetic.
  - Errors caught and corrected during drafting and exploratory verification:
    1. Corrected the constant term in `m_0 = C_F (4 zeta_2 - 5/2)` (an intermediate draft had `-3/2`).
    2. Corrected the planar spacelike double-log `L^1(0,1)` boundary from strict `kappa < 1` to inclusive `kappa <= 1`.
    3. Corrected the `N_f = 1` Pauli-Gursey source spinor matrices to `gamma^mu C` (pseudoreal, symmetric, Lorentz vector) and `gamma_5 C` (real, antisymmetric, Lorentz pseudoscalar) rather than `C gamma^mu`, and updated the Wilson-line trace factor to `Y_n^dagger J Y_{nbar}^*`.
    4. Verified the exact `N = 5` rational coefficient `3724/3645 n_f` for `gamma_ns^(2)s(5)` and fixed the intermediate integral signs in the `E_1((s+eps)m_S) - E_1(eps m_S)` expansion plus the `m_S^(-1)` scaling of the dimensionless measure `sigma` in Theorem 5.2(2).
    5. Replaced an initial `sympy.integrate` call that stalled with an exact series identity; fixed an unbound `arb.zeta(2)` call (which raised a segmentation fault, exit 139, in `python-flint`) to `arb(2).zeta()`; fixed `arb` error-ball addition via `val + arb(0, err)` and analytic-flag propagation in `acb.integral`.
    6. Updated hand-rounded 10th digits in `12 beta_0 C_F zeta_3` to match the certified `verify.py` enclosures, sharpened the `[JMX23]` remark to cite Eqs. (38) and (52) for heavy-quark-to-quarkonium `D_{Q->H}(z) = O(1/N_c)`, tightened the uniform Riemann-Lebesgue and Young-convolution edge-case arguments in Theorem 6.1(2), and tightened the measure notation in Eq. (5.14) and the `z_+` continuum density.
- **2026-12-24T08:11Z–2026-12-24T08:29Z — Independent verifier and 6-way clean-directory replay.**
  - Finalized `verify.py` (offline, zero assertions, `require()` enforcing `type(cond) is bool` and raising `RuntimeError`, zero user-level floating-point arithmetic, zero file or network I/O; note `python-flint` uses arbitrary-precision ball arithmetic internally with directed outward rounding).
  - Executed `verify.py` six times inside an isolated clean directory containing only `verify.py`, under `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`, `nice -n 10`, `ulimit -c 0`, `ulimit -v 1500000`, across flags `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `22`.
  - All 6 runs exited with status 0, produced 0 bytes on stderr, and yielded byte-identical stdout (~8 s per run, ~48 s total), saved to `check_output.txt` (`3,995` checks passed; sha256 `c7f1494317704dfe0feafc3726298670355ba7fde1feedcecd49797f1d7bdc39`).
- **2026-12-24T08:29Z–2026-12-24T08:31Z — Fresh pre-freeze collision re-check and drafting.**
  - Re-checked live `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` at 08:31:41Z: HTTP 200, `Last-Modified: Thu, 24 Dec 2026 07:56:20 GMT`, `ETag: "6b2cd024-fa534f"`, `16,405,327` bytes, `3,420` solutions across `815` problems, sha256 `69b4a7ec84283a8134244b52b6298c80210aba44c3aa62bd121e995899af7ca3`. Regex `\bPC-0*8801\b`, all five primary arXiv IDs, and `fragmentation` keywords returned zero hits.
  - Re-checked OpenRSI-Foundation/physics-commons GitHub issues (read-only, all states, head issue 6377) at 08:31:41Z for `"PC-8801" OR "PC-008801"`: zero hits.
  - Drafted `README.md` and `issue_draft.md` (with `Result:` body strictly under 1,400 characters and 1,400 UTF-8 bytes, 1 paragraph, 3 sentences, zero inline dollar signs, bare `no checking program for this problem`, four explicit placeholder entries, and both `Credit consent:` boxes unchecked).
- **2026-12-24T08:34Z — Final proof polish and log creation.** Applied the final targeted edits to `proof.md` (including `[JMX23]` remark, Eq. (5.14), `E_1` sign and `m_S^(-1)` scaling, uniform Riemann-Lebesgue and Young-convolution arguments, and `[MMP10]` `v2` label) and `issue_draft.md` (clarifying `NumPy`/`SciPy` probe-only import and `verify.py` distinction in `Notes:`), and created `log.md`.
- **2026-12-24T08:35Z–2026-12-24T08:36Z — LaTeX, hygiene, and enclosure verification.** Extracted all 103 display and 3,549 inline math snippets (189,242 bytes TeX) across `README.md`, `proof.md`, `log.md`, and `issue_draft.md`; compiled cleanly with `pdflatex -interaction=nonstopmode -halt-on-error` (exit 0, zero errors, zero missing characters, zero non-overfull/underfull warnings; 67 pages, 421,115 bytes PDF). Verified all 22 of 22 LaTeX ball enclosures in `proof.md` match `check_output.txt` verbatim, all 85 `\tag` labels in `proof.md` are unique, `verify.py` AST contains 0 `assert` statements, 0 float literals, and 0 `int/int` divisions, `issue_draft.md` `Result:` body is 1,311 characters / 1,311 UTF-8 bytes (3 sentences, 0 dollar signs), and all 27 logged `arxiv.org` GETs were verified against the fetch logs and session command history. Removed 13 trailing commas after bare `https://doi.org/...` URLs in `proof.md` Section 8, switched log headers to full ISO UTC timestamps, and re-verified LaTeX and automated release-hygiene checks prior to freezing.

## Software and CLI Tools Used

- **Verification script (`verify.py`):**
  - Python 3.13.18 (compiled with GCC 15.2.0)
  - Standard library only: `fractions`, `functools`, `sys`
  - Third-party: `python-flint` 0.9.0 (`arb`, `acb`, `ctx`)
- **Exploratory Python libraries (not imported by `verify.py`):**
  - `SymPy` 1.14.0 (exploratory symbolic checks)
  - `mpmath` 1.3.0 (exploratory numerical checks)
  - `NumPy` 2.5.5 and `SciPy` 1.18.1 (imported only in the initial environment version check; not used in any computation)
  - Standard library helpers for metadata, hashing, and extraction: `ast`, `datetime`, `hashlib`, `json`, `pathlib`, `re`, `time`, `urllib`
- **CLI utilities:**
  - `curl` 8.23.0 (HTTP/HEAD fetches and API queries, respecting `robots.txt` and crawl delays)
  - `gh` 2.46.0 (read-only GitHub issue search)
  - `pdfinfo` 26.07.0 and `pdftotext` 26.07.0 (PDF inspection and text extraction)
  - `pdfTeX` 3.141592653-2.6-1.40.29 (TeX Live 2026) (LaTeX compilation check on extracted math)
  - Standard POSIX/coreutils: `cat`, `chmod`, `cmp`, `cp`, `date`, `diff`, `env`, `free`, `grep`, `head`, `ls`, `mkdir`, `nice`, `ps`, `rm`, `sed`, `sha256sum`, `sleep`, `tail`, `time`, `tr`, `ulimit`, `wc`
