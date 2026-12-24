# Source and Verification Log (PC-90748, Issue #5781)

All timestamps are UTC on 2026-12-24.

## Problem Statement

- Catalogue entry PC-90748, issue #5781: "Lanford's theorem for inelastic hard spheres: short-time Boltzmann–Grad derivation of the nonlinear inelastic Boltzmann equation of granular gases" (`problem.md`, 155 lines, 18085 bytes, SHA-256 `8c86c23fe4d0facc239a75553f817a8dae06bb5069ec87577419e920a0f6ada6`, read in full).

## Downloaded PDFs (converted to text via `pdftotext`)

| File | URL | Fetched (UTC) | Bytes | SHA-256 | Portions read | Cited in `PROOF.md` |
| --- | --- | --- | --- | --- | --- | --- |
| `0607535v1.pdf` | `https://arxiv.org/pdf/math/0607535v1` | 2026-12-24T17:17:07Z | 513766 | `6d4ee9992de9284a93df92b05d7cc20d31acc7499331c92182a13c2fd162bdc2` | Header/TOC; Sections 1.1–1.3 (pp. 4–11, eqs. (1.3)–(1.34), Def. 1.1, Thm. 1.2, Remarks 1.3); Section 3.2 (pp. 25–26, Prop. 3.4 and proof) | Yes, as `[1]` |
| `0607536v1.pdf` | `https://arxiv.org/pdf/math/0607536v1` | 2026-12-24T17:17:08Z | 454797 | `1e56c1076bedb136eb5c55c8fabad67b852a0adbc1386b9a5716f981a3a5553a` | Downloaded and converted only; text not read | No |
| `2402.13803v2.pdf` | `https://arxiv.org/pdf/2402.13803v2` | 2026-12-24T17:17:08Z | 639571 | `ed62406b232854476ea71b67cab8a2499415c5489e8741367eb14877775b81aa` | Extracted text lines 1–300 and 4900–5249 (of 5249) | No |
| `2511.02934v1.pdf` | `https://arxiv.org/pdf/2511.02934v1` | 2026-12-24T17:17:16Z | 872823 | `806bfc591faea7d2a20a556d93656797a13213b3ca089529837f715aa2d3d80d` | Downloaded and converted only; text not read | No |
| `2512.24812v2.pdf` | `https://arxiv.org/pdf/2512.24812v2` | 2026-12-24T17:17:17Z | 8994080 | `e2245613e3ae21f949b8fba774181a69e06ee8a720675ced6e6ff8ac8418d68b` | Extracted text lines 1–250 (of 6152) | No |
| `1804.04650v1.pdf` | `https://arxiv.org/pdf/1804.04650v1` | 2026-12-24T17:35:54Z | 285475 | `e3f9c1df42c5501cc6ea59fa46e92770e4073ae06801b0420b2af4ec85dd9f7a` | Extracted text lines 1–350 (of 1520) | No |

## arXiv API Queries

The following arXiv API endpoints were queried during the literature check and bibliographic verification (no prior proof or disproof of the Task was found):

- `https://export.arxiv.org/api/query?search_query=au:Dolmaire&max_results=20&sortBy=submittedDate&sortOrder=descending`
- `https://export.arxiv.org/api/query?search_query=all:%22inelastic+collapse%22&max_results=15&sortBy=submittedDate&sortOrder=descending`
- `https://export.arxiv.org/api/query?search_query=all:inelastic+AND+all:%22Boltzmann-Grad%22&max_results=15&sortBy=submittedDate&sortOrder=descending`
- `https://export.arxiv.org/api/query?search_query=au:Burago+AND+all:collisions&max_results=10`
- `https://export.arxiv.org/api/query?search_query=all:%22semi-dispersing%22+AND+all:collisions&max_results=10`
- `https://export.arxiv.org/api/query?search_query=all:%22number+of+collisions%22+AND+all:%22hard+balls%22&max_results=10`
- `https://export.arxiv.org/api/query?id_list=math/0607535v1` (confirmed title, publication date 2006-07-21, journal reference *Journal of Statistical Physics* 124 (2006) 655–702, and DOI `10.1007/s10955-006-9096-9`).

General web searches on inelastic hard spheres, inelastic collapse, and the Boltzmann–Grad limit were also run; no additional external pages were opened or cited.

## Repository Issue Check

- 2026-12-24T18:46Z: Read-only query `gh issue list --repo OpenRSI-Foundation/physics-commons --state all --search "90748 in:title" --limit 20` returned no matching issues.

## Work Log and Abandoned Attempts (2026-12-24, UTC)

- 17:15–17:36Z: Read `problem.md` in full, ran arXiv API and web literature checks, downloaded the six PDFs listed above, and inspected the noted portions via `pdftotext`.
- 17:36–18:04Z: Designed the proof architecture and tested scaling exponents. Abandoned approaches:
  - Standard BBGKY Duhamel series with pointwise $r^{-2M}$ bounds on unbounded internal recollisions: fails because $M_k$ grows super-exponentially in cluster size $k$. Replaced by forward/backward cluster merging plus the burst lemma (Lemma 2.3), which caps recollisions per good cluster at the $k$-independent constant $S_0$.
  - Sinai dispersing-billiard wavefront estimates with fixed initial positions: complicated by the slight non-symmetry of the collision block for $r < 1$. Replaced by exact Galilean invariance of center-of-mass coordinates $(y_B, \bar{v}_B)$ and the two-scale $(\tau_0, \tau_1, \delta)$ dichotomy.
  - Direct recollision analysis on two-sided trees: replaced by a time grid of step $\delta = N^{-3/100} \ll \tau_1 \ll \tau_0$, canceling $T_0/\delta$ against $\varepsilon^2 \delta / \tau_0^3$ and reducing Way 2c to (W1)–(W4) with pure backward flow from $t' = t + \delta$.
  - Two earlier candidate exponent tuples failed to give strictly positive (W4) decay margins (yielding $-1/100$ or $0$ in Type (4, 4) or Type (3, 3)). Replaced by the final tuple in (7) ($q_0 = 504$, $K = 2018$, $\tau_0 = N^{-1/500}$, $\tau_1 = N^{-2/125}$, $\delta = N^{-3/100}$, $R_2 = N^{-1/10}$, $w_0 = N^{-4/25}$, $R_3 = N^{-1/5}$, $\theta_0 = N^{-3/20}$, $\eta_{12} = N^{-1/20}$, $\tau_m = N^{-1/10}$), giving minimum per-cluster two-recollision exponent $263/250$ and minimum Condition 1 decay exponent $1/100$.
- 18:04–18:17Z: Wrote the initial complete draft of `PROOF.md` (Sections 1–8).
- 18:17–18:46Z: Performed a full line-by-line audit of `PROOF.md` and applied corrections (including moving equation (35) into display math, tightening the $L$-power in Lemma 5.3(3) from $L^{16}$ to $L^{17}$ and in Proposition 6.2 from $L^{30}$ to $L^{34}$, clarifying the Galilean-weighted merge statement in Lemma 4.4(3c), fixing the missing shifts in Type (4, 4), tightening Subcases 3a/3b and Way 2a/2b/2c details, using a continuous cutoff in Lemma 8.3(3), and adding the explicit distributional-to-mild justification in Lemma 8.4), and added the "Relation to earlier work and role of computation" section.
- 18:40–18:47Z: Wrote `verify.py`. The first run failed on the symbolic normal-velocity-flip check because `subs({o3**2: 1 - o1**2 - o2**2})` does not reduce cubic powers `o3**3`; replaced with exact polynomial remainder `sympy.rem` modulo `o1**2 + o2**2 + o3**2 - 1`. Also ran independent in-memory sanity checks (outside the packaged files): 3D 3-ball 3-collision finite-difference Jacobian ($\rho = 0.7$ and $\rho = 1/0.7$, relative errors $4.09 \times 10^{-9}$ and $3.91 \times 10^{-9}$), Monte Carlo checks of Lemma 5.1(4) (max ratio $0.2930$) and Lemma 5.2(2) (relative errors $0.0005$ and $0.0003$), and exact rational 2-particle cluster–ghost forest factorization through $t^2$ ($42/5$, $-2601/50$, $12969/200$).

## Verification

- Final `verify.py` was executed on 2026-12-24 (18:48 UTC) with Python 3.13.18 and `sympy` 1.14.0 under `env -i PATH=/usr/bin:/bin` with `-I -B -W error` (both normal and `-O`), passing all 1452 checks, ending with `VERIFIED`, and matching `check_output.txt` byte-for-byte with empty standard error; running with `--extra` returned exit code `2` with empty standard output and `usage: verify.py` on standard error.
