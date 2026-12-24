# Work log — PC-090685 (hard hexagons, high-activity non-uniqueness)

All timestamps are UTC. Work performed by an AI agent.

## 2026-12-23

- **19:55–20:35 UTC — Intake and literature check.** Read proposal #5328 (Y. Ma), arXiv metadata/abstracts (1708.01912v3, 1803.04041v2, 1611.01115v2, 1410.2595v1, 1708.00058v3), and DataCite metadata for doi:10.5281/zenodo.25417852 (T. Correia). Checked Physics Commons tracker: #5578 (Q. Qian, accepted Milestone 1, uniqueness for $z \le 257/100$) and #5927 (J. Damböck, open, low-side claim $z \le 91/25$); no high-activity submissions.

- **20:35–21:45 UTC — Early block-Peierls prototypes and abandoned routes.**
  - Formulated the three-sublattice shift map $s_0 = (0, 0)$, $s_1 = (-1, 0)$, $s_2 = (0, -1)$, the exact six-triangle identity, and monotone closure (R1, R2 split into R2a/R2b, R3). Abandoned a boundary-only variant of R3 that broke $r(H_0) = r_0$.
  - Abandoned a 196-class $L^1$ block transfer pilot ($\rho = 12.02$), a naive 1-row pilot ($\rho = 0.3311$), an uncut 2-row band fixed point ($w_2 = 0.5279$ at $z = 25$), an uncut 1-row fixed point, and a "not both $S_L, S_R$ bad" cut rule.
  - Abandoned a 4-by-4 block-norm projection split ($\Pi_0, \dots, \Pi_3$), which inflated the $0 \to 1$ transition from $0.0277$ to $0.0577$ at $h = 12, z = 25$.

- **21:45–22:30 UTC — Microscopic Peierls tile pilots (abandoned) and shifted-cut pilots.**
  - Verified a microscopic triangle-contour Peierls lemma and a greedy maximal-independent-set completion giving $\mathbb{P}(\Gamma) \le (1 + z)^{-|\Gamma|/6}$ (500 and 200 randomized trials passed). However, $L \times L$ tile fixed-point counting diverged up to $z = 500$ ($L = 2, \dots, 5$) and, with maximal-IS completion, up to $z = 200$ ($L = 2, \dots, 4$; $L = 5$ cancelled) because single-triangle boundary slivers carry weight $(1 + z)^{-1/6}$ and branch at every vertex. Abandoned.
  - Tested shifted $[-K, K]$ clean cuts on 1-row `Ring(2h)` ($h = 9, 12, 15$, $L_x = 21$, $K = 9$). Verified the 3-base-phase Shift Lemma, six-triangle identity, core separation, dual spanning tree, and percolation trapping (400 trials per $r_0 \in \{0, 1, 2\}$). Shifted-window `OUT_L` on a half-edge inflated the weighted operator at $h = 12, z = 25$ (effective $\rho = 0.2813$), and `E_line` leaked outside $U(C)$ at $x = a$. Replaced by the unshifted predicate $H(e, r)$ on $e^\circ = \{1, \dots, L_x - 1\}$ with $L_x = 15$.

- **22:30–23:20 UTC — Unshifted $H(e, r)$ construction and `verify_hex.cpp`.**
  - Verified unshifted $H(e, r)$ combinatorics (uniqueness, flip invariance, `B_c0L` leftmost property, `R2a` corner-only, `R3` single mixed parent, monochromatic faces, Euler formula, BC edges, dual spanning tree, South-only encoding) on 500 randomized trials per $r_0 \in \{0, 1, 2\}$.
  - Wrote `verify_hex.cpp` using `iv.hpp` (persistent `FE_UPWARD`), 14-state edge automata, `Case 1(r)` inclusion-exclusion with strict $r$-goodness subtraction, exact transpose `apply_Q_bwd`, and Collatz–Wielandt bounds. Fixed three C++ vexing-parse declarations on first compile; self-test passed (transpose relative error $2.288 \times 10^{-16}$, 144-IS automata, 524-IS `Ring(6)` brute force).

- **23:20–23:59 UTC — Soundness audit, fixes, and diagnostics.**
  - *Soundness fix 1 (`R3_4` side split):* caught that without fixing the triggering corner `side` $\in \{W, E\}$ in the `R3_4` port label, copy 1 and copy 2 could satisfy `R3_4` at opposite corners of $Q_x$, defeating $\operatorname{maj}(s)$ charging. Split `R3_4` into `R3_4(r, side)` (6 subports).
  - *Soundness fix 2 (`R2b` across a clean cut):* caught during proof writing that `R2b` could cross a $0$-clean cut when $H(h_w, 0)$ holds with $\operatorname{cls}(h_w) = -1$ and $\operatorname{cls}(v_w) \ne 0$. Moved $H(h_w, 0)$ into `R2a` and changed Branch A of `apply_par_r2a` from `fP(0)` to `fA(0)`.
  - *Tightening fixes:* observed that `R3_d` has $(w_x, y) \notin A$, $\operatorname{cls}(h_w) = r_W$ (or $r_E$), and $\operatorname{cls}(v_w) \ne r'$, separating `ROOT` ($Z_{\mathrm{root}}$) from `R3_d`; proved corner mutual exclusion at each $(c_x, w_y)$, replacing multiplicative $K_W, K_E$ by additive $1 + w_{\mathrm{r34}} + \max(\dots)$; replaced full `kw` by excess $K_W - 1$ (`kw` and `kw_c1`) skipping $E_r \times E_r$; tightened `s14_gap` for empty $e^\circ$ to $r' = 0$; split near-corner `Cd_1` ($j \in \{1, L_x - 1\}$) from `Cd_in` ($j \in [2, L_x - 2]$); added damped power iteration to suppress the 2-block oscillation; summed $r_E$ outside Cauchy–Schwarz for $m \in \{0, 1\}$ and $d_1$ outside for $l = 0$ and $(l = 1, m = 0)$ `from_S` vertical.
  - Re-ran randomized combinatorial tests (500 trials per $r_0$, including `R3_d` and corner mutual exclusion) and `crosscheck.py` elementary checks (144 IS at $L_x = 9$, 2,584 IS at $L_x = 15$): passed.

## 2026-12-24

- **00:00–00:15 UTC — Exhaustive $h = 3, L_x = 9$ dominance check and parameter tuning.**
  - Ran an independent single-copy-squared DP (`check_qtrue`) over all $144 \times 144 = 20{,}736$ $(\sigma_S, \sigma_N)$ pairs on $h = 3, L_x = 9$: confirmed $\widehat{Q} x \ge Q_{\mathrm{true}} x$ entrywise on all 216 entries (ratio in $[1.7947, 18.3467]$).
  - Diagnosed the `R3_4` $\to K_W \to$ `R3_4` feedback loop caused by small heuristic $\beta_{\mathrm{r34}} = 0.125 X$ and small $\alpha_2$ (large $\alpha_2^{-1}$ on domain walls).

- **00:15–00:37 UTC — Tuning, $L_x = 12$ selection, and `check_qpar`.**
  - Tested $\beta_{\mathrm{r34}} = 0.5 X$ at $h = 9, L_x = 15, z = 60$ (diverged; $6 \times 0.5 X$ pushed $B_S$ to $2.83$). Switched to $\beta_{\mathrm{c0l}}, \beta_{\mathrm{r34}}, \beta_{\mathrm{r3d}}$ ratio floor $0.25$ (cap $0.25$) and $\alpha_1, \alpha_2$ floor $0.125$.
  - At $h = 6, L_x = 15$, $[120, 150]$, $[150, 200]$, $[200, \infty)$, and $[250, \infty)$ failed; $[300, \infty)$, $[400, \infty)$, $[500, \infty)$, and $[600, \infty)$ passed. At $h = 6, [300, \infty)$, $L_x = 9$ failed while $L_x = 12$ passed faster and with tighter bounds than $L_x = 15$ ($q_L = 0.10416$ vs. $0.11940$, $Z_{\mathrm{root}} \le 0.3959$ vs. $0.4970$). Cancelled the $h = 9, L_x = 15, [80, 90]$ probe after `heur 1` ($R3\_4$: $0.061 \to 0.091$, marginal) to certify the clean partial threshold $z_0 = 100$ first using $L_x = 12$.
  - Added $L_x = 12$ ($610$ IS) and $(6, 9)$ $K_u^{\mathrm{in}}$ separation checks to `crosscheck.py`, plus `fA(r) >= f_req` on all $r$-pure edges (including $|e^\circ| \le 1$). Verified `crosscheck.py` (exact, 128-bit `arb`, 50-digit `mpmath`) on the $h = 6, [400, \infty)$ certificate.
  - Wrote and ran `check_qpar` (independent single-copy-squared DP on $h = 3, L_x = 9$): passed $Q_{\mathrm{par, true}} x \preceq_t \widehat{Q}_{\mathrm{par}} x$ on all $60$ distinct parent-operator subports.

- **00:37–01:02 UTC — Certification of $z \ge 100$ and audits.**
  - Added direct warm-start rigorous pass, `snprintf` length checks, and `selftest` write/close checks to `verify_hex.cpp`.
  - First `verify.py` run on $[100, 130], [130, 300], [300, \infty)$ failed on interval 0 at a single entry: `d=1 Cd_in` had $F = 0.006089 > X = 0.005941$ because the heuristic `fast_cd` filter omitted $j = L_x - 3$. Added $j = L_x - 3$ to `fast_cd`, extra heuristic slack for `Cd_in` ($1.25$ update, $0.875$ threshold), and up to 2 rigorous retries if a skipped interior `Cd_in` site exceeds $X$.
  - Re-ran `-O3` vs. `-O0` self-test dump comparison (bit-identical, SHA-256 `ee65142c78529a21d4960242adf9aaf42eccca7dd0d5c86ed8238eda781db9cb`), binary audit (0 banned `libm`/`strtod` symbols, 0 FMA, 0 x87, 0 `_GLOBAL__sub_I_`, 8-byte `.init_array`), `check_qtrue` (216/216 entries, ratio in $[1.7670, 11.1360]$), and `check_qpar` (60/60 subports, $t$-sum ratio in $[1.0365, 248.7595]$).
  - Official `verify.py --threads 2` run passed (`VERIFIED`, exit 0, 539.20 s, 8 min 59.91 s wall, 792.03 s user, 36.48 s system, peak RSS 352,104 KiB, 0-byte stderr, `cert.txt` SHA-256 `f004cf68d8d176ae8ee67d01d15cd40b44055ff04106575a84f24c93c3f16b2d`, 237 `SUB` rows).
  - Passed `crosscheck.py --skip-optional` and `crosscheck.py --prec 256` (without `-O`), all 23 negative/mutation tests (8 bad CLI, 12 tampered certificates, 1 subcritical `verify_hex` run at $z = 15$ with no certificate written, 2 C++ source mutations), and `verify.py --z0 15 1` (exit 1, `NOT VERIFIED`, no certificate written).

- **01:02–01:17 UTC — Determinism check, tracker re-check, and freeze.**
  - Full `verify.py --threads 1 --skip-optional` passed (`VERIFIED`, 800.40 s, 0-byte stderr) and produced a bit-identical `cert.txt` (SHA-256 `f004cf68d8d176ae8ee67d01d15cd40b44055ff04106575a84f24c93c3f16b2d`) and `selftest.txt` matching the 2-thread run.
  - `verify.py --threads 1 --z0 300 1 --prec 256` (without `-O`) passed (`VERIFIED`, 60.20 s, 0-byte stderr).
  - Re-checked Physics Commons tracker at 01:16 UTC: #5578 closed (`accepted`), #5927 open (`needs-review`), #5328 open (`accepted`, 2 comments); no high-activity submissions. Finalized `PROOF.md`, `README.md`, and `log.md`, and froze the 8-file package for $z \ge 100$.
