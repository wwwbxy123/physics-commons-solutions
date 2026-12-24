# Work log — PC-90797 (open Sinai billiard shot-noise Fano factor 1/4)

Date: 2026-12-24 (all times UTC).
Problem: PC-90797, `https://github.com/OpenRSI-Foundation/physics-commons/issues/5818`.
Outcome: Unconditional partial result (Theorem 1, Corollary 1 covering Milestone 4(b) for windows of at least inverse-polynomial width, Theorem 2, Corollary 2, and Theorem 3(a)–(b)). The main Task (Milestone 3), Milestone 1, Milestone 2, and Milestone 4(a) remain open.
Authoring: Work carried out by an AI agent.

## 1. Timeline (2026-12-24 UTC)

- **19:18–19:20 UTC — Problem intake and existing-submission check.** Read the problem statement (`problem.md`, 121 lines; also later compared against the 120-line copy without the leading title prefix and trailing blank line, identical in body) and inspected issue #5818 comments (read-only via GitHub CLI): state OPEN, labels `type:problem` and `accepted`, created `2026-12-23T19:17:06Z`, updated `2026-12-24T07:32:23Z`, with only two automated intake comments (acknowledgement `2026-12-23T19:28:55Z` and acceptance `2026-12-24T07:32:22Z`). Searched `OpenRSI-Foundation/physics-commons` issues (all states): `"90797 in:title"` (0 matches), `"90797"` (only #5818), `"5818"` (#5818 plus unrelated #5262, #1387, #159; none opened), `"Fano billiard"` (only #5818).
- **19:20–19:42 UTC — Prior-art search and source downloads.** Checked `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (3,698 entries, 0 matching `90797`). Ran web, arXiv API, Crossref, OpenAlex, and `site:hexagonmath.org` searches for rigorous proofs of shot-noise Fano factors, transmission-eigenvalue statistics, semiclassical scattering matrices in waveguides/billiards, and small-hole escape in infinite-horizon dispersing billiards, as well as errata/corrigenda for Demers and Zhang (2011, 2013). No prior rigorous proof of the Task, Milestone 1, Milestone 4(b), or transmission-eigenvalue statistics for the open Sinai billiard was found, and no errata/corrigenda were found for Demers and Zhang (2011, 2013). Downloaded the 10 primary PDFs listed in Section 2 (pacing arXiv fetches by at least 15 s) and extracted plain text solely with `pdftotext`.
- **19:42–20:05 UTC — Both-directions analysis and proof design.** Checked for possible counterexamples or flaws in PC-90797: geometry, $D_4$ symmetry of $\Omega_0$ (lead centers $(0, 0.4)$ and $(1, 0.55)$ lie in disjoint $D_4$-orbits and off symmetry axes), the $45^\circ$ periodic orbit through $(1, 0.55)$ (carries only $O(W_K)$ flux), infinite-horizon corridors (only directions in $\frac{\pi}{4}\mathbb{Z}$ since $2R = 0.6 > 0.5$), time scales ($\tau_D \asymp K^{1-\alpha}$, $\tau_H \asymp K$, $|I_K| = \pi/(2W_K) \asymp K^{1-\alpha}/2$), and arcsine moments (mean $1/2$, $\mathbb{E}[T(1-T)] = 1/8$, ratio $1/4$). No flaw giving a disproof was found. Designed and tested the proof architecture for Sections 2–7; ran exploratory symbolic, exact-rational, ball-arithmetic, and Monte Carlo checks (see Section 3).
- **20:05–21:04 UTC — Drafting and self-audit.** Wrote `PROOF.md` (Sections 1–8 and References), `verify.py`, `README.md`, and `log.md`. Re-checked cited passages and page numbers directly against the extracted `.txt` files of [1]–[7]. Re-ran the read-only GitHub search `"90797 in:title"` (still 0 matches). Corrected several minor drafting issues caught during review (see Section 3).
- **21:04–21:07 UTC — Verification replay and final audit.** Executed `verify.py` in an isolated environment (normal, `-O`, and `--extra`), verified formatting, LaTeX balance, equation tags (1–47), SHA-256 digests, `pdftotext` parity (10/10), and 10-gram overlap against all extracted reference texts (details in Section 4).

## 2. Opened sources, SHA-256 digests, and exact portions read

All PDFs were converted to plain text via `pdftotext` only. Line counts below are `wc -l` counts of the extracted `.txt` files (each `pdftotext` output ends with a trailing form-feed character without a final newline, so line-numbered readers display one additional trailing line).

### Problem statement and catalogue

| File / URL | Bytes | Lines | SHA-256 | Portion read |
| --- | ---: | ---: | --- | --- |
| `problem.md` (PC-90797, issue #5818) | 16209 | 121 | `c64f420d1860c1b401162ff989fb547e66b7dcab94ac2fb2b72da8708c69db83` | Full text (lines 1–121) |
| `work/problem.md` (same body without title prefix and trailing blank line) | 16182 | 120 | `ef3042dfb8f961d4d6966a1a78e19b41485fa145ac78d728f087baad7d5c545e` | Diffed against `problem.md` (full diff) |
| `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` | 17509843 | — | `95d3006512a602399be6f143d2e4a32dda306b7cf66f73dacb71ed74e4bf7463` | Filtered programmatically for `90797` (3,698 total entries, 0 matches) |

### Cited PDFs (`[1]`–`[7]`)

| Ref | File and URL | Bytes | Pages | `.txt` lines (`wc -l`) | SHA-256 | Exact portions read | Role |
| --- | --- | ---: | ---: | ---: | --- | --- | --- |
| [1] | `cond-mat_9612179v1.pdf` (`https://arxiv.org/pdf/cond-mat/9612179v1`; arXiv:cond-mat/9612179v1; *Rev. Mod. Phys.* 69, 731–808, 1997; doi:10.1103/RevModPhys.69.731) | 1822065 | 85 | 11269 | `5e9f79c778e0178e58d3fd3d24916613a15625964779f6ad005c4c92e1d1b948` | Lines 1–25 (title/abstract, p. 1), 1160–1270 (Sec. I.C.2, Eqs. (1.33), (1.35), p. 9), 2350–2490 (Sec. II.A.2–4, Poisson kernel Eq. (2.12), pp. 17–18), 2700–2960 (Sec. II.B.1–3, Eqs. (2.27)–(2.38), pp. 20–21), plus page-number scan in lines 1100–1300 and 2300–3000 | Context only |
| [2] | `cond-mat_9912086v3.pdf` (`https://arxiv.org/pdf/cond-mat/9912086v3`; arXiv:cond-mat/9912086v3; *Phys. Rev. Lett.* 85, 3153–3156, 2000; doi:10.1103/PhysRevLett.85.3153) | 139632 | 4 | 599 | `c7196fd359f758fc1991d6418b4e39b6eaa3406f21fdf73df64b90ecbf34e92e` | Lines 1–250 (abstract, pp. 1–2, Eqs. (1)–(6)) | Context only |
| [3] | `cond-mat_0512516v3.pdf` (`https://arxiv.org/pdf/cond-mat/0512516v3`; arXiv:cond-mat/0512516v3; *Phys. Rev. Lett.* 96, 206804, 2006; doi:10.1103/PhysRevLett.96.206804) | 158118 | 4 | 671 | `e21b3450bd6972cd30b79277c0ab4c26d40e083073d39e870d3ca6e7d3b5843d` | Full text (lines 1–671 plus trailing line 672) | Context only |
| [4] | `cond-mat_0302204.pdf` (`https://arxiv.org/pdf/cond-mat/0302204`; arXiv:cond-mat/0302204v2; *Phys. Rev. B* 67, 241301, 2003; doi:10.1103/PhysRevB.67.241301) | 1150514 | 4 | 509 | `5b00039bfed83cb1dec9550182b58d526af7e6bffe238a915fec6d534bfb7a70` | Full text (lines 1–509 plus trailing line 510) | Context only |
| [5] | `2112.12007.pdf` (`https://arxiv.org/pdf/2112.12007`; arXiv:2112.12007v2; *Amer. J. Math.* 147(5), 1285–1330, 2025; doi:10.1353/ajm.2025.a971092) | 860016 | 34 | 2396 | `ad5a6eba667feaaed7857eb8c395402ac8a0e3dc263e8cf4c3568e27712dc7a7` | Lines 1–450 (abstract, Sec. 1–2.3, Thms. 1.4–1.5, Eqs. (5)–(6), pp. 1–8), 1800–2396 plus trailing line 2397 (end of Sec. 8, Lemma 8.7 through proof of Thm. 8.4, App. A, references, pp. 26–34) | Context only |
| [6] | `1210.1261v1.pdf` (`https://arxiv.org/pdf/1210.1261v1`; arXiv:1210.1261v1; *Comm. Math. Phys.* 324(3), 767–830, 2013; doi:10.1007/s00220-013-1820-0) | 648414 | 45 | 5355 | `f20938fe161c0b4acd775bcd26ed2df1e1dba6901b8d04438359648b528f5e7f` | Lines 1–60 (pp. 1–2), 140–360 (Sec. 2.1–2.3, Thms. 2.2, 2.3, 2.5, 2.6, pp. 3–6), 435–1620 (Sec. 2.5–3.6, (H1)–(H5), (3.10)–(3.13), Lemmas 3.2–3.5, Sec. 3.6(i)–(iii), pp. 7–17), 1720–1810 (Sec. 4, Prop. 4.1, proof of Thm. 2.2, (4.4)–(4.6), pp. 18–19), 3375–3460 (Sec. 6.1, proof of Thm. 2.5, pp. 29–30), 5315–5345 (references) | Sole external logical dependency (Sec. 7: Thm. 2 and Cor. 2) |
| [7] | `1705.08972v2.pdf` (`https://arxiv.org/pdf/1705.08972v2`; arXiv:1705.08972v2; *Int. Math. Res. Not.* 2022(24), 19431–19500, 2022; doi:10.1093/imrn/rnab254) | 800995 | 51 | 4021 | `b1c995da3827954615bb22e6d7a41e42c4fe919da8bb2419f399eb9d519fb229` | Lines 1–45 (abstract and start of Sec. 1, pp. 1–2) plus keyword search hits for Sec. 2 | Context only |

### Inspected PDFs, not cited in `PROOF.md` or `README.md`

| File and URL | Bytes | Pages | `.txt` lines (`wc -l`) | SHA-256 | Exact portions read | Reason not cited |
| --- | ---: | ---: | ---: | --- | --- | --- |
| `rm9305.pdf` (`https://www.mathnet.ru/php/getFT.phtml?jrnid=rm&paperid=9305&what=fullt&option_lang=rus`; D. I. Dolgopyat and N. I. Chernov, *Uspekhi Mat. Nauk* 64(4), 73–124, 2009; doi:10.4213/rm9305) | 1027754 | 52 | 3995 | `4fb2130ad3830488f5db75f4de1df49627a26dda2c46fedc12d8c2964c8ce9cc` | Lines 1–460, 1480–2150, 2215–2260, 3460–3505 | Superseded by the shorter proof of Theorem 2 using [6] |
| `1707.03068v1.pdf` (`https://arxiv.org/pdf/1707.03068v1`; P. Bálint, P. Nándori, D. Szász, and I. P. Tóth, arXiv:1707.03068v1; *Ann. Henri Poincaré*, 2018; doi:10.1007/s00023-018-0648-8) | 647965 | 51 | 4168 | `f14ccc89dea306ccbec7d65400b457d1800c7c4bec3bc40a4184fe23675fcff8` | Lines 1–25 plus keyword search hits (Assumption 1.3 at line 253) | Assumes finite horizon; does not cover $\Omega_0$ |
| `0705.4125v3.pdf` (`https://arxiv.org/pdf/0705.4125v3`; N. Chernov and N. Simányi, arXiv:0705.4125v3; *J. Stat. Phys.* 139(3), 355–366, 2010) | 178129 | 17 | 659 | `a86f6bba01f4159ced4b21dc2f35566804ae025a15f65cce4b7c81f011849582` | Lines 1–120 | Not needed once [6] was used |

### Blocked, failed, or discarded fetches and metadata queries

- `https://www.faculty.fairfield.edu/mdemers/research.html` and `https://faculty.fairfield.edu/mdemers/` returned HTTP 403 with a Cloudflare challenge (`cf-mitigated: challenge`). Not bypassed and not retried; used `arXiv:1210.1261v1` instead.
- `https://link.springer.com/content/pdf/10.1007/s00220-021-03984-5.pdf` returned an HTML page rather than a PDF. Deleted immediately and not retried.
- One arXiv API query (`au:Demers+AND+au:Zhang`) timed out after 20 s; not needed since `1210.1261v1.pdf` was already retrieved.
- Crossref lookups: `10.1103/PhysRevLett.96.066804` was queried by mistake (different paper) before querying the correct `10.1103/PhysRevLett.96.206804` for [3]; `10.1080/14689367.2013.797383` returned 404 (OpenAlex gave `10.1080/14689367.2013.814946`, not open access, not cited); `10.1007/s10955-010-9937-4` resolved to an unrelated paper and was discarded.
- Two web searches returned empty summaries and were replaced by OpenAlex and arXiv API queries.

## 3. Failed or superseded attempts and corrections

- **Milestone 1 via quantum ergodicity on scattering states (abandoned).** Comparing the semiclassical measure of scattering states with the flux through a shrinking opening of width $W_K$ produces an $L^2$ variance of order $(T W_K)^{-1}$, which requires $W_K \gg 1/T \asymp 1/\ln K$ and therefore stalls at the Ehrenfest barrier, leaving $W_K \asymp K^{\alpha - 1}$ open.
- **Theorem 2 via Dolgopyat–Chernov (2009) standard families (superseded).** Theorem 10 of `rm9305.pdf` requires two-sided dynamical Hölder regularity (both future and past separation times), whereas the exit indicator depends on arbitrarily many future flights. Replaced by the direct argument using [6, Lemma 3.2(b)] and [6, Lemma 3.4], which only requires Hölder regularity along elements of $T_{\mathrm{L}}^{-(K_W+1)} \mathcal{W}^s$.
- **Theorem 2 via `1707.03068v1` (rejected).** Assumes finite horizon (Assumption 1.3), whereas $\Omega_0$ has infinite-horizon corridors.
- **Theorem 3(a) via 2D Fourier integral with a cone cutoff (superseded).** Replaced by the shorter contour shift $k \mapsto k + i\varepsilon/W$ combined with a single damped zero-bounce plane-wave packet at each lead mouth (Section 6).
- **Pointwise $F(k) \to 0$ with zero exceptional set (deferred/omitted).** An attempt to eliminate $E_{W, N}$ via a singular-value rank bound $o(k)$ using a short-window Weyl law and 2D Egorov theorem was set aside to avoid substantial extra machinery; Theorem 1 already gives $|E_{W, N}| \le k_-^{-s-1}$ for every $s \ge 0$, which is explicitly stated as the scope of Corollary 1.
- **Prompt-path lower bound $\bar g_K \ge c K^{2\alpha - 1}$ for $\alpha \in (0, 1/2]$ (omitted).** Decays to $0$ for $\alpha < 1/2$ and would require additional 2D Fourier-integral and slit-edge matching beyond the Fresnel regime $\alpha \in (1/2, 1)$.
- **Exploratory classical Monte Carlo (not used in proof).** A 5,000-ray exploratory script (seed 42) gave $p_{\mathrm{trans}}$ estimates of $0.4002$ ($W=0.35$), $0.4420$ ($0.2$), $0.4663$ ($0.1$), $0.4645$ ($0.05$), $0.4855$ ($0.02$), and $0.4962$ ($0.01$); at $W=0.01$, 28/5,000 rays hit the 200,000-bounce cap (likely from a small-time cutoff `1e-13` near corners/grazing or heavy-tail orbits). It was discarded and plays no role in the proof or `verify.py`.
- **Sign and detail corrections caught during drafting and review:**
  - Fixed the WKB transport sign to $2\partial_\tau B_{j, r} = -\mathcal{L}_j B_{j, r-1}$ and the sign of $\partial_\psi y_2(0.4, 0) > 0$ in Lemma 3.3(2).
  - In Proposition 2.2, used the exponentially damped extension $(L + 1 - \xi)\sum_n v_{ln}(L) e^{-\zeta_n(\xi - L)}\varphi_n(\eta)$ so that $\tilde v \in H_0^1(\Omega_{L+1})$ holds for all $v \in V_L$.
  - In Theorem 3(b), changed $E_K \subset I_K$ from "open" to "Borel (relatively open in $I_K$)" since $I_K$ is closed.
  - In Lemma 3.4, restricted $\mathcal{B}_{\delta, 2}$ to the forward ray $x(s) + [0, \infty) v$ (ensuring at most two $\psi$-intervals near corners), redefined $\eta_j := (1 + \tau_j)\rho_j$ so that $|\beta_j' - \beta_j| \le \eta_j$ holds even when $\tau_j < 1$, and replaced a strict $<$ by $\le$ in the $|s_j|$ bound to include $\eta_j = 0$.
  - In Lemma 4.4(2), wrote the $\nu^{1/2}$ and $\nu^{-1/2}$ derivative bounds separately ($\delta_0^{-q}$ and $\delta_0^{-1/2-q}$).
  - In Theorem 1, tightened the cell-angle threshold to $h < \delta^2/8$ to absorb $-h^2$ in $1 - t^2 > \delta^2/2$, and changed $=$ to $\le$ in $e^L \rho_0 \le 2 k^{-3c}$.
  - In Lemma 7.2, increased the subinterval-count bound $M_a$ to $\lceil 2 / W^{1/2} \rceil$, discarded degenerate singletons in $K_i$, and noted that the complement of grazing and infinite-flight points is relatively open in $V$.
  - In Theorem 2, stated separately that $\mu_M(A_2^{(K_W)}) \in [\int \psi_{K_W}^-, \int \psi_{K_W}^+]$ to justify the $C_E W^{3/2} + C_\varepsilon' W$ difference bound.
  - In Section 8.2, aligned the cited page numbers of [1] to pp. 9, 17, 20 and [5] to p. 4 against the extracted arXiv texts.
  - First run of `verify.py` returned 5/7 due to two script-level issues (not proof errors): a SymPy structural `==` comparison in Section 2 (replaced with `simplify(diff) == 0`), and `arb` midpoint-radius rounding at the boundary $y_1 = 0.5$ and $\cos(0) = 1$ in Lemma 3.3 (replaced with exact rational checks for $1/2 - y_1 \ge 0$ and the exact symbolic identity $h_x = 1/5 + (3/5)\sin^2((\beta_0 - \vartheta_1)/2) \ge 1/5$, plus a 99-point 50-digit check of (25) to $< 10^{-45}$).

## 4. Verification replay

Ran `verify.py` on 2026-12-24 (21:04 UTC) with Python 3.13.18 (`sympy` 1.14.0, `python-flint` 0.9.0, `numpy` 2.5.5) under `env -i PATH=/usr/bin:/bin` with single-threaded BLAS (`nice -n 10`):

- `python3 -I -B -W error verify.py`: exit code 0 (21 s), 0 bytes stderr, 7/7 checks passed, ending with `VERIFIED` (saved as `check_output.txt`).
- `python3 -I -B -O -W error verify.py`: exit code 0 (22 s), 0 bytes stderr, stdout byte-identical to `check_output.txt`.
- `python3 -I -B -W error verify.py --extra`: exit code 2, 0 bytes stdout, 17 bytes stderr (`Usage: verify.py`).
- `python3 -I -B -O -W error verify.py --extra`: exit code 2, 0 bytes stdout, 17 bytes stderr (`Usage: verify.py`).

All 10 cached `.txt` files match fresh `pdftotext` output byte-for-byte, and normalized prose 10-gram overlap of `PROOF.md` (excluding `## References`) against all 10 extracted reference texts is 0.
