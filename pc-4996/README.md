# PC-4996: Linear leading Regge trajectories from maximizing higher-spin couplings

- **Problem:** PC-4996 (`PC-004996`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-4996
- **Claim:** `partial result` (no official checking program; no milestones)
- **Checker verdict:** `no checking program for this problem`

## Summary of Results

Under the explicit dispersive assumptions (A1)--(A3) of `proof.md` Section 2 (crossing-symmetric massless four-point scattering, finitely many simple finite-spin poles below a threshold $M^2$, an arbitrary nonnegative UV spectral measure on $[M^2, \infty)$, and fixed-transfer Regge decay $o(s^N)$ for $N \in \{-2, 0, 2\}$ or planar $N \ge 0$), we combine explicit all-level unitary four-point primal amplitudes, self-contained analytic dispersive theorems, and six exact-rational $D = 10$ dual functionals certified over all $\mu \ge M^2$ and all even spins $\ell \ge 0$. Every primal amplitude constructed is meromorphic with only simple poles, finitely many spins per pole, and no accumulation point (neither infinite-spin towers $A_{\text{IST}}$ nor Coon-type accumulation points are used; higher-point factorization and a microscopic UV theory are not claimed for the non-string constructions). All proofs are self-contained for $4 \le D \le 6$; for $7 \le D \le 10$, primal positivity of the open-superstring residue polynomials invokes the refereed theorem of Mansfield (JHEP 07 (2025) 179, arXiv:2502.20372). Unrefereed preprints are never used as premises.

| Result | Scope and key hypotheses | Main statement |
|---|---|---|
| Lemma 1 & Lemma 2 | $D \ge 4$ (1a--d), $D = 10$ (1e--g), $4 \le D \le 10$ (1h); $D \ge 5$, $\varepsilon \in (0, 1/100]$ (Lem. 2) | Explicit $D = 10$ Sonin--Pólya and shifted-$\nu$ Bessel bounds ($Q_2 = 61/100$, $K(\infty) < 44$), 3-IBP identity, $R_n^{\text{I}}$ positivity, and universal smearing lower bound $\frac{19}{200}(1 + (X/2)^{5/2})^{-1}$ for $W_k$ ($k = 0, 1, 2, 3$). |
| Lemma 3 & Cor. 3.1 | (A1)--(A3); $D \ge 4$ (3a--b), $D \ge 5$ (3c) | Self-contained mass concavity and gravitational $m_{(N+4)} \le 2 m_{(N+2)}$; vanishing windows for [1, Figs. 3--5], including Fig. 3 $M^2 = 8$ window $\approx [2.6180340, 2.7017787]$ (excludes $3$), Fig. 4 $M^2 > 9/2 - 2\sqrt{2}$ (excludes $1/2$), and Fig. 5 global vanishing for $M^2 > 7 - 3\sqrt{3}/2 \approx 4.4019238$ (including $M^2 = 4.5$). |
| Theorem 1 | $D = 4$, $K > 0$, $a \in [1, 3K]$, $M_0 = K + a - 1 \in \mathbb{Z}_{\ge 1}$ | Divided-difference family $A_{K,a}$ and $stu$-symmetrization $F_{K,a}$ with simple poles $s_n = (a+n)^2/(a+n+K)$, strictly positive $D = 4$ partial waves at all levels $n \ge 1$ and allowed spins, and $O(\vert s \vert^{-1})$ Regge decay ($D = 5$ fails for $A_{10,1}$ at $n = 20$, $\ell = 0, 2$). |
| Theorem 2 & Cor. 2.1 | $D = 4$, $M^2 > m_{\text{next,lin}}^2$ (Cor. 2.1(ii): $4 \le D \le 10$, $N = 2$) | High-threshold counterexamples where the linear-point residue vanishes while a nonlinear primal is strictly positive: (a) planar exact (S-iso) at $(1/3, 8/7, 5/3)$; (b) $stu$ spin-threshold (S-thr) at $(1, 5, 8)$; (c) $stu$ (S-thr) with any $G_N > 0$ at $(1/13, 9/14, 32/29)$. Also asymptotic sharpness of mass concavity as $K \to \infty$ and a decoupled spin-0 spectator note at $(1/2, 3, 5)$. |
| Theorem 3 | $N \in \{0, 2\}$, exact (S-iso), fixed $g_N > 0$, $\eta = 8\pi G_N / (g_N m_1^2)$; $D \ge 5$ (a), $5 \le D \le 10$ (b) | $\lim_{\eta \to 0^+} \sup \lambda_{3, N+4}/(g_N m_3^{2N+2}) = 0$ whenever $m_2 < (m_1 + m_3)/2$ (on $m_2^2 = m_3^2/2$ iff $m_1^2/m_3^2 > 3 - 2\sqrt{2} \approx 0.17157288$). Low-threshold ($M^2 \le m_{\text{next,lin}}^2$) shifted-intercept Q2 counterexamples at $(1, 5, 7)$ (DBI) and $(1, 3, 4)$ (VS-0) for small $\eta \in (0, \eta_0)$. |
| Theorem 4(a) | $D = 10$, $N = 0$, (S-iso), $(1, 5/2, 5, 7)$, $g_0 > 0$, $G_N \ge 0$ | $\lambda_{3,4}/(g_0 m_3^2) \le \frac{4300211}{315000000} + \frac{545991832369697287}{5103761005200000}\eta < 0.013652 + 106.98\,\eta$; for $\eta \in (0, 10^{-5}]$, strictly below DBI $\frac{125}{858\pi^2} \approx 0.0147612447$ at $m_2^2 = 3$. |
| Theorem 4(b) | $D = 10$, $N = 0$, $G_N = 0$, (S-iso), $(1, 5, 7)$ | $\lambda_{3,4}/(g_0 m_3^2) \le 0.014619$ on $[2.61, 2.66]$, $\le 0.016785$ at $3$, and $\le 0.014487$ on $[3.12, 5]$; every global maximizer over $(1, 5]$ lies in $(2.66, 3.12)$. |
| Theorem 4(c) | $D = 10$, $N = -2$, $G_N > 0$, two-state (S-iso), $m_2^2 = 1$, $M^2 = 3/2$ | For $\lambda_{2,2} m_1^6 / (8\pi G_N m_2^2)$: $\le \frac{10979281}{76125000} < 0.144228$ at $m_1^2 = 1/2$ and $\le \frac{1608379}{15225000} < 1/9$ on $[1/4, 37/100]$; global maximizer in $(0.37, (2 - \sqrt{3/2})^2] \subset (0.37, 0.601021)$ (note: $[1/4, 0.37]$ is not excluded for $\lambda_{2,2} m_2^4 / (8\pi G_N)$). |

**Not resolved here (left open):** exact linearity for $G_N = 0$ in strict (S-iso) when $M^2 \le m_{\text{next,lin}}^2$ (e.g., inside $(2.66, 3.12)$); $stu$-symmetric strict (S-iso) Q1 counterexamples for spins $\ge N$ at $M^2 > m_{\text{next,lin}}^2$ and $D \ge 5$ nonlinear-trajectory primals at $M^2 > m_{\text{next,lin}}^2$; weak-gravity Q2 decoupling in $D = 4$ at $M^2 \le m_{\text{next,lin}}^2$; $N \in \{0, 2\}$ with $G_N > 0$ and no massive pole below $m_2^2$ (or general $\eta$); the exact maximizer in $N = -2$ normalized to $G_N$ alone (and whether a unitary $N = -2$ primal with $\lambda_{2,2} > 0$ exists for $M^2 \in (9/2 - 2\sqrt{2}, 9/4)$); and primal counterexamples in $D > 10$.

## Method

Mass concavity is proved by a fixed-step analytic continuation sublemma on a locally compact $(x, \hat b)$ space combined with Gegenbauer log-convexity and Cauchy--Schwarz (or Hölder for Lemma 3(c), anchored by the universal $D \ge 5$ smearing kernel of Lemma 2). Theorem 1 reduces Chebyshev-$U$ positivity of the divided-difference residue at $s_*(n) = (n+K)^2/n$ to the $D = 5$ open-superstring residue (proved via the $D = 6$ contour formula of [3]) and pulls back to $s_n < s_*(n)$ via the spherical embedding $S^2 \hookrightarrow S^3$. Theorem 3(a) extracts uniform higher-moment and $\vert g_3 \vert$ bounds from improved sum rules and passes to a weak-$*$ limit as $\eta \to 0^+$. Theorem 4 uses six exact-rational dual functionals (denominator $10^6$, discovered by floating-point linear programming and listed in `proof.md` Appendix A), certified in 128-bit `arb`/`acb` ball arithmetic via monotone large-$b$ tails, 3-IBP decoupling, shifted-$\nu$ Bessel eikonal boxes, and centered finite-$(\ell, x)$ covers with exact-`Fraction` gap-free partition checks.

## Files

| File | Contents |
|---|---|
| `README.md` | This overview, scope, sources summary, and reproduction command. |
| `proof.md` | Complete proof, Section 1.4 per-theorem prior-art comparison table, Appendix A exact dual certificates, and References [1]--[16]. |
| `verify.py` | Standalone offline verifier (`fractions.Fraction`, SymPy, `python-flint` `arb`/`acb`; no float literals, no `float()`, no `assert`, `1205016` strict `require()` checks). |
| `check_output.txt` | Exact verbatim stdout of `verify.py` (12 lines, 0 bytes stderr). |
| `log.md` | Chronological UTC work log of literature checks, derivations, errors/fixes, and verification runs. |
| `issue_draft.md` | Submission issue draft with placeholders for materials, AI tools, trajectory, and contributors, and unchecked consent boxes. |

## Sources Used

Full bibliographic details and URLs are in `proof.md` (References) and `issue_draft.md`. Directly opened refereed sources: [1] Huang, Ricossa, Riva, Tsai, PRL 137, 041603 (2026), arXiv:2510.07991v1; [2] Caron-Huot, Mazáč, Rastelli, Simmons-Duffin, JHEP 07 (2021) 110; [3] Arkani-Hamed, Eberhardt, Huang, Mizera, JHEP 02 (2022) 197; [4] Mansfield, JHEP 07 (2025) 179 (sole external theorem used as a premise, for $7 \le D \le 10$); [5] Cheung, Remmen, JHEP 01 (2023) 122; [6] Cheung, Remmen, PRD 108, 086009 (2023); [7] Bhardwaj, Spradlin, Volovich, Weng, PRD 110, 106016 (2024); [8] Albert, Knop, Rastelli, JHEP 02 (2025) 157; [9] Berman, JHEP 08 (2025) 066; [10] Berman, Geiser, JHEP 06 (2025) 168. Directly opened unrefereed preprints (context/comparison only, never used as premises): [11] arXiv:2606.09980v1, [12] arXiv:2610.31578v1, [13] arXiv:2612.07430v1, [14] arXiv:2612.07900v1, [15] arXiv:2612.35453v1. Unopened classic cited for historical context only via [3, Ref. [5]]: [16] Goddard, Thorn, Phys. Lett. B 40 (1972) 235--238.

## Reproduction

Requires Python 3.13.18, SymPy 1.14.0, and `python-flint` 0.9.0 (no network access; runs single-threaded in roughly 60--90 seconds under a 1.5 GiB virtual-memory limit):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py | diff -u check_output.txt -
```
