# Research, Provenance, and Verification Log — PC-90736

**Date:** 2026-12-24 (all timestamps UTC)
**Problem:** PC-90736 (`OpenRSI-Foundation/physics-commons#5731`)
**Outcome:** Partial result (Theorems 1–4 unconditional, Theorem 5 conditional; Theorem 1(c) computer-assisted). Parts 1–3 of the Task and Milestones 1–4 remain open.

## 1. Problem input and repository checks

- `problem.md` (16,810 bytes, 120 lines, timestamp `2026-12-24 17:27:44Z`, read in full):
  - SHA-256: `ba938906bece8d5f3d2de2138cd8d8aa874e6c6b5d08217430cb98b8085ae2a6`
- GitHub issue (read-only API check): `https://github.com/OpenRSI-Foundation/physics-commons/issues/5731`
  - Comments checked via `OpenRSI-Foundation/physics-commons/issues/5731/comments`: 2 comments by `Schuture` (auto-intake acknowledgment `2026-12-23T18:54:15Z`; acceptance as PC-90736 `2026-12-24T03:30:54Z`).
  - Issue search in `OpenRSI-Foundation/physics-commons` for `PC-90736` returned only `#5731` (no existing solution issues).

## 2. Downloaded and inspected references (all cited for context only)

All PDFs were fetched from `https://arxiv.org/pdf/<id>.pdf` (with `/` preserved for legacy IDs) and converted to plain text via `pdftotext`. No external theorem from any listed paper is invoked in `PROOF.md`.

| Key | arXiv ID / URL | Fetched (UTC) | Bytes | SHA-256 | Portions inspected |
| --- | --- | --- | --- | --- | --- |
| `[BP99]` | `https://arxiv.org/pdf/math-ph/9905004v1.pdf` | `2026-12-24 18:11:37Z` | 110,091 | `2fa28c80441094385473f2a02fb7660b8c1bece79c03311e018eb8756ee15058` | Title, abstract, Section 1 opening (text lines 1–70 of 595) |
| `[DFPR20]` | `https://arxiv.org/pdf/1908.07450v2.pdf` | `2026-12-24 18:20:30Z` | 332,753 | `5e4b67faf28d5f1c0ef0e936bb8eaba75c276cba40fa0088d867ad14908cbcf5` | Title, abstract, Section 1 setup and Section 1.2 Theorem (text lines 1–25, 120–220, 238–256 of 5001) |
| `[DL26]` | `https://arxiv.org/pdf/2605.28473v1.pdf` | `2026-12-24 18:11:37Z` | 669,153 | `39a615fe3fe285a5753e993e87608a4e228177618e7d230f449b43a1e0b2a2d2` | Title, abstract, Section 1 opening (text lines 1–120 of 1458; unrefereed preprint) |
| `[EFG11]` | `https://arxiv.org/pdf/1102.2028v1.pdf` | `2026-12-24 19:06:15Z` | 726,875 | `478c43c65621b88c0430d998e6838d6f86369f32dc0a6ef64121b246e7317d03` | Title, abstract, and $t_c = 0.305 \pm 0.001$ passage (text lines 1–35, 365–382 of 973) |
| `[FFU06]` | `https://arxiv.org/pdf/math-ph/0509060v2.pdf` | `2026-12-24 18:20:31Z` | 273,910 | `3b4bf9cb9af4992383fcdad2fdf0d19b801fe00da8143daee146b3a483ce7f34` | Title, abstract, Section 1, Theorems 1.1–1.2 and discussion (text lines 1–60, 120–255, 295–308 of 1705) |
| `[Gro26]` | `https://arxiv.org/pdf/2612.19847v1.pdf` | `2026-12-24 18:11:36Z` | 505,678 | `a043730044fb02e3e8287c6bade21871e29b5979023d5263a4a8cf8615930e6d` | Title, abstract, main text (lines 1–480, 705–735 of 1756; unrefereed preprint) |
| `[Kom05]` | `https://arxiv.org/pdf/math-ph/0505022v3.pdf` | `2026-12-24 18:11:36Z` | 186,134 | `28908a70bbc26829dbe34e2364f0b66e77c30776aab22724f6ff9074313a0ce7` | Title, abstract, Sections 1–2 opening (text lines 1–250 of 1743) |
| `[Lam21]` | `https://arxiv.org/pdf/2012.09687v3.pdf` | `2026-12-24 18:11:37Z` | 279,985 | `7ba278ad00ec5f37950eff85c8e5156ac0ef50ce2f3bc6032148417305b9c567` | Title, abstract, introduction and setup (text lines 1–350 of 922) |
| `[MNW26]` | `https://arxiv.org/pdf/2602.16566v3.pdf` | `2026-12-24 19:06:14Z` | 525,046 | `f973c065ce06a5d880a0ef08de56280ce9121317cf37a1b6f00b6a4bd08d136e` | Title, abstract, Section 1 opening (text lines 1–30 of 5003; unrefereed preprint) |
| `[SPW20]` | `https://arxiv.org/pdf/1908.09188v2.pdf` | `2026-12-24 19:06:13Z` | 345,560 | `5a38a7e99f32d8f8535113f819ae84b3f8f2ebf9beb8cbf6a1ab446b1e315461` | Title, abstract, Section 1 opening (text lines 1–45 of 2832) |
| `[TW21]` | `https://arxiv.org/pdf/2105.10692v3.pdf` | `2026-12-24 19:06:44Z` | 184,216 | `fdd9b87b0afe8402394a6841c1897b8ac0397c54164f45af70cd0a2f13b0e213` | Title, abstract, main theorem incl. Eq. (10), Supplemental Sec. A and Theorem A.1 (text lines 1–270, 790–845 of 1315) |

### Additional URLs and queries not cited in `PROOF.md`

- `https://arxiv.org/pdf/1404.6377v2.pdf`: returned an HTML notice stating `Paper 1404.6377v2 withdrawn` (SHA-256 `6ef6382133263991ef2a6064d49846313f54b9f24005c5b43cc8a9bdeb900e77`). Deleted; not cited.
- arXiv API (`https://export.arxiv.org/api/query`) metadata/abstract lookups only (PDFs not opened; not cited): `2506.10319v4`, `2211.14365v4`, `2610.31541v1`, `1612.02478v2`, `2604.24743v1`, `2301.06905v3`, `2110.09465v2`, `2303.08596v1`, `2612.31448v1`, `2603.29562v1`, `cond-mat/0412034v1`, `2410.14394v4`, `2203.17183v3`, `2509.00536v3`.

## 3. Summary of proof development and abandoned directions

- **Height-function delocalization (abandoned for Milestone 1):** The spatial gradient constraint $n_j = 1 + h_j - h_{j-1} \ge 0$ is asymmetric, and the bosonic hopping factors violate the Holley (FKG) lattice condition for the imaginary-time height-function distribution (recorded analytically on $P_3$, $N = 3$ in Remark 6.1 of `PROOF.md`). The two-copy spin-height mapping and a hard-core multi-subsite encoding likewise fail the lattice condition at weak coupling.
- **Unconditional static density-response bound (abandoned for Theorem 5):** Bond reflection positivity fails without particle-hole symmetry, site reflection positivity failed in a small-system check at $L = 4$, and the repulsive Hubbard–Stratonovich auxiliary-field representation lacks positivity of the $N$-particle trace. Theorem 5 is therefore stated explicitly as conditional on (21).
- **Full Milestones 1–2 via constructive RG / Fröhlich–Spencer (not achieved):** Controlling the complex Berry phase together with large-field amplitude fluctuations and the $n_j = 0$ boundary in the untruncated model remains open.
- **Strong coupling (Theorem 1):** Replaced truncated non-overlapping loops with the forward-gauge identity and uniform excess-strand pairing in the continuous-time Dyson expansion, yielding the full Gutzwiller mean-field lobe and RPA bound (1(a)), the analytic disjoint-triple bound $g_c \ge (351/449165)^{1/3} > 0.0921$ (1(b)), the $K = 48$ one-step-memory Collatz–Wielandt bound $g_c \ge 1000/9387 > 0.1065$ (1(c)), and explicit strong-coupling asymptotics using a depth-2 unitary circuit trial state (1(d)).
- **Weak coupling (Theorem 2):** An initial two-particle sub-box estimate lost $N_s^3/(4h)$ and was replaced by the canonical sub-box Lemma 4.1 (losing $N_s^2/(4h)$ without $c$-number substitution or $N_+$ localization), paired with coarse Neumann-cosine orthogonality, the Heisenberg/AM–GM Lemma 4.2, and a weighted kinetic subtraction $\theta_r = 1/(2r)$ to obtain both the $O(g^{-3/5})$ energy lower bound and mesoscopic coherence up to $r \sim g^{4/5}(\ln g)^{-1/2}$.
- **Weak-coupling gap decay (Theorem 3):** Replaced a Jastrow trial state (which needed a fourth-moment bound) with disjoint-block smooth Susskind–Glogower CPTP channels on $L = m(R + 1)$, needing only $\langle N_B^2 \rangle \le 2 R^2$ and yielding $\Delta_c(g) \le C g^{-4/5}\sqrt{\ln g}$.
- **Structural reductions (Theorem 4):** Replaced a global $\hat b_0$ displacement (which mixed the $L \to \infty$ and $R \to \infty$ limits) with a localized Dirichlet-sine coherent displacement $D_{4R}(\alpha)$ combined with the $L^1$ height-localization bound (Theorem 4(b)), preserving the exact $L \to \infty$ before $R \to \infty$ order.

## 4. Verification

- Environment: Python `3.13.18`, `numpy` `2.5.5`, `scipy` `1.18.1`, `sympy` `1.14.0` (single-threaded BLAS/OpenMP enforced inside `verify.py`).
- `verify.py` contains 13 checks (`ALL 13 CHECKS PASSED`, ending with `VERIFIED`), including:
  - untruncated $L = 6$ exact-diagonalization checks matching all 6 gap values and 3 $G_6(0..3)$ vectors in `problem.md`, plus Section 2 bounds;
  - brute-force enumeration of the excess-strand pairing bijection on 71 random periodic $L = 3$ worldlines (`max_occ = 5`; 303 forward-slot, 177 holon-slot, and 67 special-hop fibers; `max_ratio = 1.0000000000`);
  - symbolic, exact-rational, and exact-diagonalization checks for Theorems 1(a), 1(b), 1(d), 2, 3, 4, and 5;
  - exact arbitrary-precision integer Collatz–Wielandt certificates for Theorem 1(c) ($K = 48$, $9216$ states, 40-digit directed-rounded 26-term Taylor-series bounds for exponentials with argument halving, scale $10^{12}$, witness scale $10^{10}$):
    - $\mu = 37/100$: $\le 9.386034 \le 9387/1000$ (`v_min/v_max = 0.4495`);
    - $\mu = 39/100$: $\le 9.379497 \le 9387/1000$ (`v_min/v_max = 0.4417`);
    - $\mu = 30/100$: $\le 9.850303 \le 986/100$ (`v_min/v_max = 0.4231`);
    - $\mu = 47/100$: $\le 9.779630 \le 986/100$ (`v_min/v_max = 0.4137`).
- Executed with `env -i PATH=/usr/bin:/bin /path/to/python3 -I -B -W error verify.py` and with `-O`: both exited `0` with `0` stderr bytes and stdout byte-identical to `check_output.txt`. Executed with `--extra`: exited `2` with `0` stdout bytes and `usage: verify.py` on stderr.
