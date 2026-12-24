# Work Log — PC-90753 (Anchored Toom Interface)

All timestamps are in UTC on 2026-12-24. All PDFs were inspected as extracted text (`pdftotext`) or LaTeX source; no access barrier was bypassed. Nothing was published, posted, or modified externally.

## Problem Statement and Repository Queries (Read-Only)

- **Problem file:** `problem.md` (125 lines, read in full), SHA-256 `89334094febcf79adea1deafb4bf35af85022df7945a6dda4c17268eb9678e17`. Matches live `OpenRSI-Foundation/physics-commons` issue #5787 (`state: open`, `updated_at: 2026-12-24T04:50:50Z`) up to a single trailing newline added by `jq`.
- **GitHub queries (read-only):**
  - `OpenRSI-Foundation/openrsi-physics` issue #5787 and `/comments` — returned HTTP 404 (wrong repository); followed by `gh repo list OpenRSI-Foundation --limit 10` and `gh repo list openrsi --limit 5` to locate `OpenRSI-Foundation/physics-commons`.
  - `OpenRSI-Foundation/physics-commons` issue #5787 and `/comments` — checked at 17:14 UTC and re-checked at 18:08–18:18 UTC; 2 automated comments by `Schuture` (`2026-12-23T19:26:24Z` intake acknowledgement and `2026-12-24T04:50:48Z` acceptance as PC-90753), no substantive comments.
  - `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "90753 in:title" --limit 10` (18:08 UTC) — 0 matching issues (no existing submissions).

## Opened Sources, Downloads, and SHA-256 Digests

### Cited in `PROOF.md` (all four are published papers; consulted in the pinned arXiv versions below)

| Ref | File | Source URL | Pages / Format | SHA-256 | Extent Read |
| --- | --- | --- | --- | --- | --- |
| [1] | `1405.7837v2.pdf` | `https://arxiv.org/pdf/1405.7837v2.pdf` | 17 pp. PDF | `da43b3114c4bd5136707d5903ec172ad08f84dfccfebb1eb93a0d485ff79f741` | Full text (881 lines); re-checked Eqs. (3), (7), (11)–(13), (15), (17)–(18), (22)–(28), (36)–(40), p. 8, Section 5 C snippet (p. 11), and Table 1. |
| [2] | `1501.04746v3.pdf` | `https://arxiv.org/pdf/1501.04746v3.pdf` | 49 pp. PDF | `665d9923d2cf32dd121a953318de15ee926d2f27c2d91af900e1f6e835b71643` | Lines 1–800 and 1700–1760 plus targeted checks of Theorems 1.1–1.2, p. 6 variance remark, Lemma 2.9, Lemma 4.6, and Section 5.1. |
| [3] | `9905084.pdf` | `https://arxiv.org/pdf/math/9905084` (v4) | 65 pp. PDF | `4aa0b9cfaedbfe4177571b11b458426a271c9304b9e5a92afea40f6dd9459e27` | Excerpts of pp. 1–16 (Section 1 p. 4, Definitions 1–2, Eqs. (2.6)–(2.10), (3.1)–(3.7), Theorem 3.1) and Section 7–8 lines 3170–3380. |
| [3] | `9905084.eprint` | `https://arxiv.org/e-print/math/9905084` (v4) | gzipped tar (LaTeX source) | `d3f5cc0fc35d517979191c8f5dd37a8b4d3e879b506c92f7932c8a2526e37ba0` | Excerpts of `boxes.tex`, `intro2.tex`, `dist.tex`, `results.tex`, `summI.tex`, `depoiss.tex`, `pf.tex`, and `proof.tex` to verify the `\symmS` symbol omitted by `pdftotext`, Eq. (3.2), Eq. (3.7) at $\beta = 0$, and $q = -u$ in Painlevé II. |
| [4] | `0505012.pdf` | `https://arxiv.org/pdf/math-ph/0505012` (v2) | 7 pp. PDF | `ead42af429e996d18de63fa90deb1125c0424f649cf3443042a4928bac2de365` | Full text (444 lines); verified Eqs. (12)–(13), Proposition 1 (Eq. (16)), and Eqs. (33)–(36). |

### Inspected Only (not cited in `PROOF.md`; no logical dependence)

| File | Identifier / Authors | Source URL | Pages | SHA-256 | Extent Read |
| --- | --- | --- | --- | --- | --- |
| `1610.07765v1.pdf` | arXiv:1610.07765v1 (N. Crawford, W. De Roeck) | `https://arxiv.org/pdf/1610.07765v1.pdf` | 32 pp. | `d3cb911380f35dc3e96dc24df14c287ab6e17111a2d2bf8bf422cc8fadef8ac3` | Lines 1–400, 590–760. |
| `0608400.pdf` | arXiv:math/0608400v3 (M. Balázs, T. Seppäläinen) | `https://arxiv.org/pdf/math/0608400.pdf` | 28 pp. | `5b9a036c167ccac2d04063066d77011e3bec5b0484c187b376559edd72280f87` | Lines 1–1050, 1200–1500. |
| `9910019.pdf` | arXiv:math/9910019v1 (J. Baik, E. M. Rains) | `https://arxiv.org/pdf/math/9910019` | 17 pp. | `07dd7ab7068b1482af34a6f41e56f9ed1e9c55de89e9b46b624e6099ac253f33` | Lines 1–950 of pp. 1–12. |
| `2004.05833.pdf` | arXiv:2004.05833v1 (J. Salez) | `https://arxiv.org/pdf/2004.05833` | 23 pp. | `b77b607a8e8b34aa0788d8ee071af059310c93f62dbbaaac5efb51eaeecf4809` | Excerpts of pp. 1–2 and pp. 4–8 (not needed once Theorem 2 and Theorem 3 avoided log-Sobolev inequalities). |
| `2612.02452v1.pdf` | hexagon:2612.02452v1 (X. Peng, unrefereed) | `https://hexagonmath.org/pdf/2612.02452v1` | 16 pp. | `13f94f8a5a3eb7fa763ab0da133946dba2376b48e41841abe260476607379ba1` | Lines 1–500. |
| `2612.02098v1.pdf` | hexagon:2612.02098v1 (S. Armstrong, unrefereed) | `https://hexagonmath.org/pdf/2612.02098v1` | 133 pp. | `94992e5c5f4acd9707b0371b55dc11c7c4c25bb5c2a971f72dff488b8d8977b8` | Pages 1–6 only. |

### Metadata APIs, Failed Fetch, and Web Searches

- `https://export.arxiv.org/api/query?id_list=math/9905084,math-ph/0505012,2004.05833` — verified arXiv versions and journal reference/DOI for [4] (`J. Phys. A: Math. Gen. 38 (2005) L557-L561`, `10.1088/0305-4470/38/33/L02`).
- `https://api.crossref.org/works/10.1215/S0012-7094-01-10921-6` — verified publication metadata for [3] (`Duke Math. J.` 109, no. 2, 205–281, 2001-08-15).
- `https://projecteuclid.org/journals/annals-of-probability/volume-26/issue-4/Logarithmic-Sobolev-inequality-for-some-models-of-random-walks/10.1214/aop/1022855885.pdf` — returned non-PDF HTML; deleted immediately, not bypassed, not cited.
- Web literature searches (27 queries, 17:14–17:49 UTC) covering: anchored Toom interface / Toom fluctuations (2020–2026), Crawford–Kozma, possible errata or sign discussions for [1] (`1405.7837` / `042116`), Toom Burke property / tandem queues / integrability, Balázs–Seppäläinen $2/3$ coupling and second-class particles, Quastel–Valkó / graded sector condition / 1D superdiffusivity (2022–2026), Subramanian–Barkema–Lebowitz–Speer, hexagonmath preprints (one query returned an empty response and was not retried), Baik–Rains, Ferrari–Spohn, and exclusion / Bernoulli–Laplace log-Sobolev inequalities. No prior proof of Milestone 1, Milestone 2, the Task, or the Toom Burke property was found.

## Chronological Work Log (UTC, 2026-12-24)

- **17:13–17:20 UTC:** Read `problem.md` in full, checked issue #5787, downloaded and read `1405.7837v2.pdf`, `1501.04746v3.pdf`, `1610.07765v1.pdf`, `0608400.pdf`, and `2612.02452v1.pdf`, and ran prior-work searches. Verified constants (1.1)–(1.4) symbolically and discovered the exact Burke property (Theorem 1) via the tilted single-site matrix $Q_1(z_+, z_-)$ and tensor-product induction (2.1)–(2.3).
- **17:20–17:30 UTC:** Computed stationary moments of $\nu_n^{(1/8)}$ for small $n$ and ran an exploratory C multispin Monte Carlo check at $\lambda = 1/8$ ($N = 128000$: $n = 10$ rescaled mean $+0.4074$, var $0.6803$, skew $-0.1666$; $n = 100$ rescaled mean $+0.4203$, var $0.5393$, skew $-0.1583$; $n = 1000$ rescaled mean $+0.4738$, var $0.4510$, skew $-0.2246$; $n = 5000$ run cancelled after 60 s to conserve CPU). Traced the opposite sign to [1, Eqs. (17), (26)–(28)] and the bit convention `todo=randword()|first;` in [1, Section 5, p. 11].
- **17:30–17:42 UTC:** Tested and ruled out several routes toward $n^{2/3}$ and a fixed-$\lambda$ disproof (listed under Failed / Abandoned Attempts below); inspected pp. 1–6 of `2612.02098v1.pdf`. Developed the monotone min–max height comparison (Lemma 3.1), boundary-conditioning reduction (Proposition 3.3), and the self-contained dyadic swap–Feynman–Kac proof of Theorem 2 ($O_\lambda(n^{3/4}(\log n)^{7/4})$ for $\lambda \in (0, 1)$, $O(n^{1/2}(\log n)^5)$ at $\lambda = 1$) using the first/last-index product identity (4.9) to avoid $2^R$ terms.
- **17:43–17:50 UTC:** Downloaded `9905084.pdf`, `9910019.pdf`, `0505012.pdf`, and `2004.05833.pdf`; queried arXiv and Crossref metadata APIs. Proved Theorem 3 (uniform Dirichlet-form bound via $L_{\mathrm{anc}}^{(n)} = L_{\mathrm{B}}^{(n)} - L_{\mathrm{bdy}}^{(n)}$ and bipartite swap operator $L_{\mathrm{BL}}$) and Theorem 4 (coupling of $N_n$ to Hammersley's process on $\Delta_L$, $D_k(\pi) = 2\mathcal{L}_k$, and analytic bound $F_1(0) > e^{-1/5} > 4/5$ via $K_0 = UV$).
- **17:50–18:05 UTC:** Drafted `PROOF.md` and `verify.py`.
- **18:05–18:17 UTC:** Performed a line-by-line audit of `PROOF.md` against `problem.md` and the four cited sources (including saving and hashing `9905084.eprint` at 18:08 UTC and re-checking issue #5787 and existing submissions). Tightened wording and minor details: clarified step size $\pm 2$ of $J_n$ in the summary, added the $\eta(0) \sim \pi_n^{(p)}$ clause in Theorem 1(3) and $t = 0$ remark in its proof, renamed $C_1(K)$ to $C_{\mathrm{sym}}(K)$ in Theorem 2(2), changed "Equivalently" to "In particular" before (1.12), wrote $g_y^{(R)}$ explicitly, spelled out predictability and $L^1$ integrability of the martingale integrand in Section 4.3, noted $\sum_{d=2}^\infty (d-1) 2^{-(d-2)/2} < \infty$ in Section 4.5, replaced the filtration remark in Proposition 6.1 with an explicit conditioning-on-$\Pi$ and lumpability argument, verified $L^2/2 - L \log L > 2$ for $L \ge 4$ in Lemma 6.2 and $L_{0, m} \ge 2$ in (1.12), clarified why the two sign reversals in [1] sit in parallel routes and do not cancel, and added Section 7 (Relation to Earlier Work and Role of Computation). Expanded `verify.py` (symbolic $n = 2$ Burke check, $n = 4, 5$ in (4.4), explicit (4.16) and exact-rational constant checks, all $n = 1, \dots, 10$ stationary moments, Fredholm-determinant moments of $Y \sim F_1(2s)$, little-endian `dtype="<u8"`, removal of an unused array, and `VERIFIED` / `NOT VERIFIED` status line).
- **18:17–18:22 UTC:** Ran `verify.py` in isolated mode (normal, `-O`, `--extra`, and a second normal replay at 18:20 UTC), generated `check_output.txt`, wrote `README.md` and `log.md`, and completed the formatting and digest checks.

## Failed / Abandoned Attempts

1. **Exact integrability / Yang–Baxter:** Two-site queue interchangeability fails (for a tested pair with $\lambda_1 \mu_1 = \lambda_2 \mu_2 = 1$, $\lambda_1 \ne \lambda_2$, and zero input, the characteristic-polynomial difference is $-\frac{5}{6} x z_- z_+ \ne 0$), and $\|[L_+, L_-]\| = 1$ on the $N = 4$ ring; the bidirectional-push Toom model does not reduce to PushASEP.
2. **Balázs–Seppäläinen $n^{2/3}$ second-class-particle coupling:** Unlike ASEP, $J''(\mu, \lambda)$ changes sign at $\mu_* = (1 - \lambda^{1/3})/(1 + \lambda^{1/3}) < \mu_0(\lambda)$, so there is no environment-independent blocking measure ordering class-2 and class-3 discrepancies. An exploratory C simulation of two-class overtaking at $\lambda = 0.01$, $\delta = 0.02$ showed discrepancies clustering with $O(1)$ overtaking rates per particle (ratio $r_- / r_+ \approx 0.811$).
3. **Ungraded sector comparison (Quastel–Valkó / Peng type):** Unlike finite-range ASEP, where the flux difference against TASEP vanishes identically, the Toom flux $J(\mu, \lambda)$ has nonzero derivatives of all orders $\ge 3$, obstructing an ungraded sector comparison for $L_{\mathrm{Toom}} - c L_{\mathrm{TASEP}}$.
4. **Fixed-$\lambda$ disproof of the Task:**
   - Proving $\mathbb{E}[M_n] \ge \mu_0 n$ reduced to the same unresolved class-2 vs. class-3 ordering, and would still require uniform integrability of $(M_n - \mu_0 n)_+ / n^{1/3}$ (or a median/log-concavity bound) to contradict weak convergence to $F_1(2s)$.
   - A parabolic-barrier $k$-block left-tail lower bound $e^{-C s^{3/2}}$ (to beat $F_1(-2s) \sim e^{-c s^3}$) required $m^{2/3}$-scale characteristic localization, which is stronger than the $m^{3/4}$-scale bound of Theorem 2.
   - Real-rootedness of the generating polynomial of $M_n$ was observed at $n = 8$, but cannot persist as $n \to \infty$ if the limit is non-Gaussian (since real-rootedness with diverging variance forces a Gaussian limit).
5. **Pointwise $n^{1/2}(\log n)^{-C}$ variance lower bound via entropy ODE and multislice log-Sobolev inequality:** Would additionally require $\mathbb{E}_{\nu_n}[(K_j - p_0 \ell)^2] \le C\ell$ for $\lambda < 1$ and an exponential discrepancy-speed (or run-length tail) bound under $\nu_n$. Replaced by the shorter, unconditional Theorem 3 (using only (1.9), the bipartite swap operator, and [2, Theorem 1.2]).

## Verification Record

Environment: Python 3.13.18, `numpy` 2.5.5, `scipy` 1.18.1, `sympy` 1.14.0 (single-threaded BLAS enforced inside `verify.py`).

- `env -i PATH=/usr/bin:/bin <python> -I -B -W error verify.py`: exit `0`, 0 bytes on stderr, ~18 s wall time, stdout written to `check_output.txt` (ends with `VERIFIED`); independent replay matched `check_output.txt` byte-for-byte (`cmp` exit `0`, 0 bytes on stderr).
- `env -i PATH=/usr/bin:/bin <python> -I -B -O -W error verify.py`: exit `0`, 0 bytes on stderr, ~30 s wall time, stdout byte-for-byte identical to `check_output.txt` (`cmp` exit `0`).
- `env -i PATH=/usr/bin:/bin <python> -I -B -W error verify.py --extra`: exit `2`, 0 bytes on stdout, stderr `Usage: verify.py (takes no arguments)`.
- `PROOF.md` tag check: 54 unique sequential `\tag{}` labels (`1.1`–`1.12`, `2.1`–`2.4`, `3.1`–`3.8`, `4.1`–`4.20`, `5.1`–`5.6`, `6.1`–`6.4`); zero duplicates; all internal `(x.y)` references resolve (the only other `(x.y)` string is `[3, Definition 2, Eq. (2.9)]`).
