# Source and Verification Log — PC-90767 (Issue #5814)

Date: 2026-12-24 (UTC). All source inspections, searches, drafting, and verification runs recorded below were performed on 2026-12-24 UTC (initial package completed at 18:45 UTC; independent isolated `verify.py` replays and review completed by 19:01 UTC).

## Problem Statement

- Issue: PC-90767 (#5814), *The universal roughening jump in the two-dimensional solid-on-solid model: Gaussian free field limit with variance multiplier 2/π at the roughening point*.
- File: `problem.md` — SHA-256: `7f69ea6c9a3ac02e72eb06497a652dbc98f77dc0ba8055a24393599cd1eb65e3` (read in full, lines 1–130).

## Opened PDFs and Extracted Text (via `pdftotext`)

### Cited in `PROOF.md`

1. P. Lammers, *A dichotomy theory for the height functions of the BKT transition*, arXiv:2211.14365v4 (25 July 2026).
   - File: `refs/lammers2026.pdf` (pre-fetched copy; text `refs/lammers2026.txt`).
   - SHA-256: `ab6d100bbbcdc04c6297422ba890db668842be27273b242718a531c7f6b23a3e`
   - Inspected: title/header, Sections 1.2–1.3 (Definitions 1.1–1.4, Theorems 2, 4, 5, 6, Conjectures 3 and 7), and Lemma 5.1.
   - Role: context and model notation only (`[1]`); not used logically.

2. P. Lammers and S. Ott, *Delocalisation and absolute-value-FKG in the solid-on-solid model*, arXiv:2101.05139v2 (24 April 2023); published in *Probab. Theory Relat. Fields* 188, 63–87 (2024), doi:10.1007/s00440-023-01202-y (journal metadata from `problem.md`).
   - File: `refs/lo2024.pdf` (pre-fetched copy; text `refs/lo2024.txt`).
   - SHA-256: `b3bc337447171f80cb4ccf6dddf7a2f6222f605925dcf526b4274de224e24e21`
   - Inspected: title/abstract, introduction excerpts, Sections 2.1–2.2 in full (Definitions 2.1–2.4, Theorems 2.5–2.8).
   - Role: sole external theorems used logically (`[2]`), strictly for $(0, (\log 2)/4] \subset R$ via Theorems 2.5 and 2.7.

3. D. van Engelenburg and M. Lis, *On the duality between height functions and continuous spin models*, arXiv:2303.08596v1 (15 March 2023); published in *Probab. Math. Phys.* 6, 1291–1325 (2025), doi:10.2140/pmp.2025.6.1291 (journal metadata from `problem.md`).
   - File: `refs/vel2025.pdf` (pre-fetched copy; text `refs/vel2025.txt`).
   - SHA-256: `257e25702371fecd594c279a8f04fb7e5e6f1c9823f925cf73b03c60b204690b`
   - Inspected: title/abstract, Lemma 2.2, Section 3 (Corollary 3.1), Section 4.5–4.6 excerpts, Section 5 excerpts (Lemma 5.2).
   - Role: context only (`[3]`); not used logically.

4. R. Bauerschmidt, J. Park, and P.-F. Rodriguez, *The discrete Gaussian model, I. Renormalisation group flow at high temperature*, arXiv:2202.02286v2 (5 September 2023); published in *Ann. Probab.* 52, 1253–1359 (2024), doi:10.1214/23-AOP1658 (journal metadata from `problem.md`).
   - File: `refs/bpr2024.pdf` (pre-fetched copy; text `refs/bpr2024.txt`).
   - SHA-256: `2c83c613f6ab00027a7267cd999a5d89639210658f8ee91501da099e88dd57d2`
   - Inspected: title/header, grep hits for Theorem 1.1 and $8\pi$, Section 8.1 (Proposition 8.1).
   - Role: context only (`[4]`); not used logically.

5. OpenAI, *BKT universality for height and planar spin fields*, repository `github.com/openai/math`, 24 September 2026, unrefereed preprint.
   - File: `refs/oai_bkt.pdf` (pre-fetched copy; text extracted via `pdftotext`).
   - SHA-256: `5e6a8df09e021c4a114360d4bda50622ccac64d51150045a3df299565b133152`
   - Inspected: Section 1 and table of contents (pp. 1–10), Section 2 in full (pp. 11–24), Sections 3.1–3.3 and start of 3.4 (pp. 25–38), Sections 9.1–9.2 (pp. 135–138), and Section 10.2 excerpts (pp. 155–158).
   - Role: methodological attribution for the strategy of Sections 2–3.3 (`[5]`); not invoked logically (all lemmas are proved from scratch for the SOS potential).

6. S. Ott and F. Schweiger, *Quantitative delocalization for solid-on-solid models at high temperature and arbitrary tilt*, arXiv:2505.16804v2 (4 September 2025).
   - URL fetched: `https://arxiv.org/pdf/2505.16804v2` (saved as `os.pdf`).
   - SHA-256: `bcc94fd184af100d12c25f72e16a3fdbe3df002f5988e535f824495ecb1bb8ed`
   - Inspected: title/abstract, Sections 1.1–1.4 (Theorem 1.1), Sections 2.1–2.2, Section 3 excerpt, Section 4 excerpt.
   - Role: context only (`[6]`); not used logically.

7. S. Armstrong and W. Wu, *The scaling limit of the continuous solid-on-solid model*, arXiv:2310.13630v2 (23 October 2023).
   - File: `refs/aw2023.pdf` (pre-fetched copy; text `refs/aw2023.txt`).
   - SHA-256: `5152ab2a15582773590f2b5b3448f32a63fe52db8a912ed841813b8d48ecb3b5`
   - Inspected: title/abstract, Section 1 (introduction), start of Section 2.1.
   - Role: context only (`[7]`); not used logically.

### Consulted for background only (not cited in `PROOF.md`)

8. P. Dario, D. van Engelenburg, and C. Garban, *The impact of disorder and non-convex interactions on delocalisation of height functions*, arXiv:2604.24743v1 (27 April 2026).
   - URL fetched: `https://arxiv.org/pdf/2604.24743v1` (saved as `deg.pdf`).
   - SHA-256: `4b1f7127943a3581f1cd3b4e0735ff7206275be92039c60d96c31db265b785e1`
   - Inspected: title/header, Sections 1.1–1.3 excerpts (Definitions 1.1, 1.5, 1.7, 1.8, 1.10, 1.11; Theorems 1.2, 1.6, 1.9, 1.12), Section 4.1.3 and Section 4.6–4.7.1 excerpts.

9. S. Buchholz, C. Cotar, and F. Schweiger, *Gradient Gibbs measures with non-convex potentials and the universality class of the Gaussian Free Field*, arXiv:2608.14526v1 (14 August 2026).
   - File: `refs/bcs2026.pdf` (pre-fetched copy; text `refs/bcs2026.txt`).
   - SHA-256: `755d03081e38f485705565186297c0f13eaeb192be9489ce9ff7442ebb3dbfdd`
   - Inspected: title, abstract, and table of contents excerpt.

10. H. Duminil-Copin, K. K. Kozlowski, P. Lammers, and I. Manolescu, *Gaussian free field convergence of the six-vertex model with $-1 \le \Delta \le -1/2$*, arXiv:2603.06268v1 (6 March 2026).
    - File: `refs/dklm2026.pdf` (pre-fetched copy; text `refs/dklm2026.txt`).
    - SHA-256: `fe9ec40ea8b09c17ac0d762a7af9f0e744e7a06111f427bc1d047448727a4627`
    - Inspected: title, abstract, and table of contents.

11. OpenAI, *Gaussian free-field limits of weighted integer Lipschitz heights*, repository `github.com/openai/math`, 6 October 2026, unrefereed preprint.
    - File: `refs/oai_lip.pdf` (pre-fetched copy; text `refs/oai_lip_intro.txt`, `refs/oai_lip_sec4.txt`).
    - SHA-256: `3dae0156982e5d205484a60ebb25c02591cf8a67cb7ce0ea0abf5486bdaaa61b`
    - Inspected: abstract, table of contents, Section 1, and Section 3.4–4.5 (pp. 27–36).

12. D. Goel, *The Nelson–Kosterlitz (1977) universal jump equals $2/\pi$ in two-dimensional XY and Villain models*, hexagon:2612.02327v2 (17 December 2026), unrefereed preprint.
    - URL fetched: `https://hexagonmath.org/pdf/2612.02327v2` (saved as `goel.pdf`).
    - SHA-256: `3098e0fb665b39b3b5a46c6df50bebac7e1986800eaef1d492139f8d956b59a5`
    - Inspected: title/abstract, Section 1 (pp. 1–3), section headings, and bibliography entries for the cited OpenAI preprints.

## Web Searches and API Queries

- Web search: `"2612.02327" OR "Nelson-Kosterlitz (1977) universal jump equals" Goel hexagonmath` (summary inspected; PDF fetched directly from `https://hexagonmath.org/pdf/2612.02327v2` above).
- Web search: `"BKT universality for height and planar spin fields" OR "universal jump" "2/pi" "solid-on-solid" OR "discrete Gaussian" 2026` (summary inspected; no additional PDFs opened).
- Web search: `"openness" "8\pi" OR "above 8\pi" "sine-Gordon" "renormalization group" "Dimock" OR "Falco" OR "Bauerschmidt"` (returned empty/error; no results opened).
- GitHub API (read-only): `repos/OpenRSI-Foundation/OpenRSI-Physics/issues/5814/comments` (returned HTTP 404; wrong repository name). Follow-up check on 2026-12-24T19:02Z against `repos/OpenRSI-Foundation/physics-commons/issues/5814` confirmed `open`, labels `type:problem,accepted`, 2 comments, and `search/issues` for `"PC-90767" in:title` returned 0 matching issues.

## Development Notes and Approaches Not Pursued

- An initial plan targeting only a conditional one-probe reduction to the GFF (building on `arXiv:2505.16804v2`) and a brief check of reflection positivity in `refs/oai_lip.pdf` (Section 4) were superseded by adapting the structural-comparison and annular-exploration framework of `refs/oai_bkt.pdf` (Sections 2–3.3) directly to the SOS potential via four SOS-specific ingredients: the threshold-replica coupling (Lemma 2.2), the bare flow MGF via sublattice refinement and rank-one determinant peeling (Lemma 2.4), primal seam-weakening with coarse-shift Poisson summation (Lemma 4.1), and exact discrete bond splitting (Lemma 5.2).
- The reverse inequality $\sigma^2(\beta_R) \le 2/\pi$ (openness of $\{\beta > 0 : \sigma^2(\beta) > 2/\pi\}$) was not attempted in this submission: in `refs/oai_bkt.pdf` it requires a separate local-entry cluster expansion and finite-range multiscale renormalisation-group analysis, `refs/bpr2024.pdf` (Proposition 8.1) starts at $K_0 = 0$ with a different regulator, and `hexagon:2612.02327v2` relies on unrefereed preprints; in addition, SOS has linear rather than quadratic large-field growth. It is left explicitly open.
- In `verify.py` check `[16]` (Lemma 4.3 reflected-torus field), the initial 2D FFT grid (`ng = 128`) under-resolved the cutoff annulus `[1/16, 1/8]` and was raised to `ng = 512` alongside a 1D radial Gauss–Legendre check whose tolerance was adjusted from `1e-13` to `1e-11` for float64 cancellation (`1.96e-13` observed error against `rcpp` of order $10^3$).

## Verification Notes

- `verify.py` was executed in an isolated environment (`env -i PATH=/usr/bin:/bin`, flags `-I -B -W error`, both normal and `-O`) with Python 3.13.18 and NumPy 2.5.5, and its stdout was recorded in `check_output.txt`.
- Extra-argument handling was checked with `verify.py --extra` (exit code `2`, `usage: verify.py` on stderr, empty stdout).
