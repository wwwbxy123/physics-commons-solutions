# Work log — PC-90592 (UTC)

All work was carried out on 2026-12-23 by an AI agent. Timestamps are UTC.

- **2026-12-23 17:03–17:28 — Problem selection, tracker, and literature check.**
  Read PC-90592 problem statement (issue #4164), accepted solution #5087 (D. Titov, $U < 653941/1000000$), and arXiv:2312.03907v1 §7.2.1 (Y. Ishii, Question 29). Checked Shmalo Zenodo records 25089522 and 25157681 ($h < 0.66$) and Peng (hexagonmath 2612.02028v1, computability only). Zenodo API lookup of concept record 25143854 initially returned an empty title; later resolved via DataCite API (17:38 UTC: Z. He, 2026-12-13, in-principle computability, no numerical value claimed). Also opened issue #5151 (upheld wording challenge on bounded full orbits outside $\Lambda$), arXiv:2503.11150v1 metadata/abstract, and Hénon (1976) PDF (visually verified eq. (14) on p. 76).

- **2026-12-23 17:15–17:28 — Exploratory numerical and cover pilots.**
  Floating-point orbit probes measured $\max \|DF^6\|_2 \approx 101.18$ ($\frac{1}{12}\log 101.18 \approx 0.3847 < 0.465$) and $\max \|D^2 F^6\|_F \approx 1.04 \times 10^4$, showing $C^2$ ($r = 2$) regularity suffices to keep slow-curve rescaling below the entropy.
  *Failed attempt:* first cover pilot (`henon_pilot.cpp`) hung past 60 s and was cancelled because starting at level 6 without clipping to $S$ or clamping indices allowed overhanging boxes to escape past $q^-$. Fixed by clipping to $S$ (valid since $F(S) \subset S$) and clamping to the grid; ran in under 2 s. A crude square-box `(G, Y)` pilot (`henon_pilot2.cpp`) gave pure-$G$ $\approx 0.5118$ ($k = 12$) and combined $U \approx 0.6119$ (inflated by square-box aspect ratio).

- **2026-12-23 17:34–17:37 — Prototype v1 (`pilot_gy.cpp`, failed on wrapping).**
  Thin-strip `G` + square-box `Y` with `L_Y=11, L_H=8, L_d=6, L_eps=13, m_Y=6, k_G=12`. Built in 9.19 s (`max_lam=10.405`, `log/m=0.3904`), but failed: `n_yfb_all=16310`, `n_yfb_col=327475`, and 100% of `G`-nodes were bad (`g_cols=0`, `rho=122.7` at `U=0.55`). Root cause: plain-interval propagation of `DF^m` and `(vx, vy)` lost common-scale correlation in slopes, and fixed `k_G=12` with a hard `diam <= 2*H` check rejected leaves whose vertical thickness expanded past `2*H`.

- **2026-12-23 17:42–17:48 — Exact trapping/exterior checks and prototype v2 (`pilot_gy2.cpp`).**
  Verified in exact `Fraction` and integer arithmetic: conjugacy of all 4 vertices, $F(S) \subset \operatorname{int}(S)$ (min margin `102552517/57057812500` at `(2, 3)`), and $1/64$-grid exterior pruning of $[-2, 2]^2 \setminus \operatorname{int}(S)$ (`26822 -> 3` boxes in 8 iterations, `max x <= -25/16`).
  Replaced plain-interval tangent/cone with 2D rotated-remainder `Aff2`, forward projective (Riccati) tangent + normalized curvature `tw = |w|/rho^3`, exact-determinant fast-cone in `Y`, midpoint-anchored `h_y = delta * H`, and stopping-time `k in [k_min, k_max]`. First run (`L_H=8, L_d=6, L_eps=13, L_stop=0.25`): `n_yfb_all=0`, `n_yfb_col=510`, `NG=55769`, `g_bad=569`, pure `G` passed `U=0.480` (`rho=0.98623`), while full `GY` failed (`rho=1.52` at `U=0.60`) due to the 510 fallback columns (costing `~264 * V_L`) and `H / eps_Y = 32` (`yn=65`).

- **2026-12-23 17:52–18:03 — Prototype v2 sweep with `L_eps=10` and dynamic `all_slow`.**
  Added adaptive `Q_s` bisection, dynamic `all_slow` in `Y`, `O(n)` `nth_element` threshold selection, and damped power iteration.
  - A1 (`L_H=8, L_d=6, L_eps=10, L_stop=0.5, rsp=0.5`): `n_yfb_all=0, n_yfb_col=0, gfb=0`, `NG=123084`; full `GY` passed `U=0.550` (`rmax=0.98924`, M2), `U=0.500` gave `rho=1.16562` (timed out at 240 s before printing `U=0.468`). Bottleneck was `maxG/medG ~ 190` at the fold tip `(1.780, -0.096)` because `G -> Y` dropped at `t=0` assuming `|kappa| <= K_0 = 4096`.
  - A2 (`L_H=9, L_d=6`): `NG=393638` (`gg/gc=2.73`), pure `G` passed `0.474`, timed out at 240 s.
  - B1 (`L_H=9, L_d=7`): `NG=339466`, pure `G` gave `rho=1.00083` at `0.468`, timed out at 300 s before `GY`.
  - B2 (`L_H=10, L_d=7`): aborted at `MAX_NG=500000` (`gi=1325`) due to unclipped intercept evaluation on wide leaves.

- **2026-12-23 18:05–18:23 — Prototype v3 (`pilot_gy3.cpp`): M3 and M4 reached.**
  Added `m_leaf`-clipped intercept `r_in_col`, `O(M)` bucketed column packing, two curvature tiers (`K_1=16`, `K_0=4096`), exact-determinant curvature bound `kap_Y` on `Y` fast pieces, factored delayed `F^t` drop (`t_drop=12`), and `FE_UPWARD` Collatz–Wielandt check. Also verified 17/17 algebraic identities in SymPy (`check_algebra.py`).
  - C1 (`L_H=8, L_d=6, L_stop=0.5, rsp=0.5`): `yt0=11` of `1873425`, `NG=56776`, `gg/gc=1.04`, `avg_eff_yl=0.123`; `U=500/1000` passed (`rho_up=0.887476`, M3); `U=0.480` gave `rho=1.00705`.
  - C2 (`L_H=9, L_d=7, L_stop=0.5, rsp=0.25`): `NG=169109`, `gg/gc=1.05`, `avg_eff_yl=0.043`; `U=474/1000` passed (`rho_up=0.998939`, M4).
  - C3 (`L_H=9, L_d=7, k_min=6, L_stop=1.0, rsp=0.5`): `NG=236048`, `U=474/1000` passed (`rho_up=0.998287`), timed out at 600 s before printing `0.472` (pure `G` `rho=1.03407` at `0.470`).

- **2026-12-23 18:23–18:52 — Production verifier (`verify_henon.cpp`) and `delta/H` tuning.**
  Wrote `iv.hpp`, `verify_henon.cpp` (deterministic batched multithreading, exact-dyadic literals, strict integer CLI, no `strtod`/`atof`, no banned `libm` symbols, inline single-target `ColGrp`, open-addressing `GKeyMap`, `noinline` rounding guards), `crosscheck.py`, `verify.py`, and `PROOF.md`.
  *Compile fix:* first compile of `verify_henon.cpp` failed with 4 `-Werror=vexing-parse` errors (`int(n_threads)` / `size_t(n_threads)`); fixed with `static_cast`.
  - Diagnostics D1–D3 (`L_H=8, L_d=6, U=474/1000`): showed `ic_split = 245896 / 4114647` (6.0%) was the main remaining overcount (`delta/H = 4`). Disabling fallback `k` (D2, `k_fb_min=99`) failed badly (`g_bad=9955`, `rho_hi=1.6989`).
  - E1 (`L_H=9, L_d=6, L_stop=1/2, rsp=1/4, ugen=1`, `delta/H=8`): `ic_split` dropped to 1.47%; verified `U=470/1000` (`rho_hi=0.995270780561`) in 116.02 s.
  - E2 (`L_H=10, L_d=6, L_stop=1/2, rsp=1/4, ugen=2`, `delta/H=16`): `ic_split` dropped to 0.69%; verified `U=468/1000` (`rho_hi=0.996451846640`) in 407.91 s.
  - E3 (`L_H=10, L_d=7, L_stop=1/2, rsp=1/4, ugen=2`, `delta/H=8`): `ic_split` rose to 2.28%; `U=467/1000` failed (`rho_hi=1.013992351147`) in 470.75 s.
  Selected E2 with reduced rational `U = 117/250 = 0.468`.

- **2026-12-23 18:52–18:57 — Pre-official determinism and smoke checks.**
  Verified `-O3 == -O0` on `--selftest-dump`; at `L_H=8, L_d=6, U=485/1000` (exercising all four `Y`-modes: `slow=44166, dyn=128, SG=88, Vb=156280`), `--threads 1` and `--threads 2` produced byte-identical `cert.txt` and `state.bin` (and identical stdout modulo timings); standalone 80-bit `long double` CW checker (`check_cw_indep.cpp`), 128-bit `arb` EIV (19 `Y`, 17 `G`), and 50-dps `mpmath` all passed; subcritical `U=474/1000` exited nonzero without writing `cert.txt` or `state.bin`.

- **2026-12-23 18:58–19:23 — Official run and final audits.**
  Official run `python3 -I -B -O verify.py --threads 2` (Python 3.13.18, `g++` 15.2.0, `python-flint` 0.9.0, `mpmath` 1.3.0) finished in 514.92 s reported (8:35.73 wall, 1,358,248 KB peak RSS, empty stderr, exit 0, `VERIFIED`), saved verbatim in `check_output.txt`: `NY=200662`, `N0=67`, `NG=460915` (`t0=2533`, `empty=0`, `g_bad=2072`, `bad_runs=2075`, all with `t >= 1`), `y_cols=7007256`, `g_cols=107157234`, `modes=(slow=44166, dyn=0, SG=0, Vb=156496)`, `rho_hi=0x1.fe2eefbab62bdp-1` ($\le 0.996451846640 < 1$, slack $\ge 0.003548153360$), `cert.txt` SHA-256 `906d79c67415d30e30109fdb9bdc89177a434e8c81eb5f0c02fb3228d6c6df62`, `state.bin` SHA-256 `1dbac80f31e68db2d78b53ee1a8f9db23490e5280ccb5f9bd0862dbe6d74d0c0`.
  - Standalone 80-bit `long double` `FE_UPWARD` CW checker (`check_cw_indep.cpp`, no shared headers, independent Taylor `exp(-k*U)`) passed on all 200,662 `Y`-nodes and 460,915 `G`-nodes (`rho_ld=0.996451846639577984`; `YN`, `YL`, and `G` ratios all lie `1.70e-15` to `3.12e-15` below the binary64 bounds).
  - Stdlib-only `crosscheck.py --stdlib-only` (`-I -B -O`) passed (38.50 s, `VERIFIED`); 256-bit `arb` EIV `crosscheck.py --prec 256` (without `-O`) passed (16 `Y`-nodes, 19 `G`-nodes, 32.71 s; `mpmath` 0.96 s, max relative residual `1.814e-51`, `VERIFIED`).
  - Negative-test suite (`neg_tests.py`, `-I -B -O`): 94 passed, 0 failed (CLI, `cert.txt`, and `state.bin` mutations).
  - Full-scale subcritical check `verify.py --threads 2 --U 467 1000` (`-I -B -O`) exited 1 with `NOT VERIFIED` (`rho_hi=0x1.01e419bc5ec6ep+0`, printed `1.007386787881`, `fails=862239`) and wrote neither `cert.txt` nor `state.bin`.
  - Static and binary audits on the final files: 0 `assert` statements in C++ and Python, 0 `eval`/`exec`/`compile`/`__import__` calls, all floating-point literals exact binary64 (`iv.hpp`: 15 unique decimal, 7 unique hex; `verify_henon.cpp`: 38 unique decimal, 8 unique hex), 0 banned `libm`/`strtod` symbols in `nm -u`, 0 FMA/x87 instructions, no global constructors, and `main` / `ThreadPool::worker_entry` call `rig::self_test()` / `rig::set_round_up()` immediately after their prologues.
  - Populated `PROOF.md` §7.2 and `README.md` with outward-rounded decimals verified in exact `Fraction` arithmetic (18 bounds). Full-text proof review corrected the $2\varepsilon$ vs. $\varepsilon/2$ parenthetical in §1, renamed the indexed projections $\pi_r$ to $\Pi_r$ in Proposition 3.3 to avoid colliding with $\pi_1$, aligned coordinate-index notation, formatted weight ranges with $\times 10^k$, and clarified nearest-rounded printed `arb` ratios and §7.3 scope. Verified LaTeX balance, cross-references, citations, LF endings, source SHA-256 digests, and redaction, and re-checked the Physics Commons tracker at 19:23 UTC (only #4164, #5087, and #5151 for PC-90592).
