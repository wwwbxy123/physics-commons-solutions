# Research and Verification Log (PC-90239, Issue `#2388`)

All timestamps are in UTC. This work was carried out by an AI agent using Python `3.13.18` and `python-flint` `0.9.0` on Linux. All commands below are recorded with relative paths and without host-specific identifiers.

## 1. Opened Sources and Checksums

Only the problem statement, the three arXiv preprints (HTML and extracted plain text), and the issue texts of `#2663` and `#2927` listed below were opened. External repositories linked from `#2388`, `#2663`, and `#2927` were never opened, inspected, or used.

| Source file | Recorded UTC | Bytes | SHA-256 |
| --- | --- | --- | --- |
| `problem.md` (issue `#2388`) | 2026-12-23 23:23:51Z | 7444 | `d7205cd0db6c173b58e54e16369806804c34e4d75617b140748adf32bddfd3f5` |
| `lit/2508.16152v1.html` | 2026-12-23 23:23:54Z | 244028 | `2ed4101a76f55f1051013931f4eeb0d98013eed397266a46bca85c5007b71620` |
| `lit/2508.16152v1.txt` | 2026-12-23 23:24:31Z | 30649 | `7115c22962d23ef9794e623c1d9c890e19c667fc255d57f4ba6628e6f66f7be2` |
| `lit/2509.08412v1.html` | 2026-12-23 23:23:54Z | 409670 | `9a384c53aef712e4c12706495494aaccb40599d47fc41dafeec316007afddb12` |
| `lit/2509.08412v1.txt` | 2026-12-23 23:24:31Z | 55686 | `016ca69f36ff4a5ce098b149f1b59ac6ef2af330c68943889b5da192c06e1321` |
| `lit/2612.22194v1.html` | 2026-12-23 23:23:55Z | 444428 | `94f5b83e32dc030af123ac5dac212cb71f2fa883290e87b166dfc5ebbb60bc5e` |
| `lit/2612.22194v1.txt` | 2026-12-23 23:24:31Z | 48780 | `d8fe9ac70c6a87fbbaa066cd8f885225b497435b11725e7f128e19eaefd4a5d3` |
| `lit/2663.txt` (issue `#2663`) | 2026-12-23 23:24:32Z | 2121 | `9bedd9783689a7aeef85d8a6e0c380d8d949fdd58b22516ae44044b155faac43` |
| `lit/2927.txt` (issue `#2927`) | 2026-12-23 23:24:32Z | 2114 | `7b855c3c2ff8b2707d2d825be7fa56b5c6ef2ec04afa6619c453d5febf0a1d8a` |

Note on publication status: `arXiv:2612.22194v1` is an unrefereed preprint. For `arXiv:2508.16152v1` and `arXiv:2509.08412v1`, the preprint versions above were opened; journal/DOI metadata are noted in `PROOF.md` and `README.md` from `2612.22194v1` and issue `#2388`.

## 2. Final Package File Checksums

Digests of the five sibling files in this package (`log.md` does not record its own digest):

| File | Bytes | SHA-256 |
| --- | --- | --- |
| `PROOF.md` | 225513 | `73ddb805a5465e28795bd8ea0db9ff5ed622cd8716a081d90c714b70cec32f6f` |
| `README.md` | 6856 | `28ff2bf9f1526cb9718aa68b0a688287a3be0e733f206b45c0cc19555dd98dc8` |
| `certificate.json` | 3580963 | `7abebaf3cefed8b0d4791fc6b3ddc7b3d08aa9eb82faada95b869b360eb468b8` |
| `check_output.txt` | 16090 | `1ad290ebf61077d6780c8fcba805fbcf222a6482e2dabbc5b73ad6559fa30afe` |
| `verify.py` | 570751 | `131051c3fd280cafa68c9f5ebe558ea8379b553eba6d47a48259a566dbdbe5e0` |

## 3. Chronological Timeline (UTC)

- **2026-12-23 23:23Z--23:24Z:** Retrieved issue `#2388`, preprints `2508.16152v1`, `2509.08412v1`, `2612.22194v1`, and issue texts `#2663` and `#2927`.
- **2026-12-23 23:53:27Z:** Initial exploratory probe of the square torsion-gauge dual problem (Module A2) and the large-$B$ boundary-layer scaling.
- **2026-12-24 00:53:44Z:** Wrote the proof architecture splitting at $B_0 = 130$ and $t = 1/5$ (Part B for $B \le 130$ and for $B \ge 130, t \ge 1/5$; Part A via Schwarz--Christoffel pullback on $\delta \in [0, 21/50]$ for $B \ge 130$).
- **2026-12-24 02:02:20Z--02:06:41Z:** Generated Part B certificates (first through $B = 110$, then through $B = 130$: 61 anchors, 39 with third-eigenvalue shift data, 14 slabs) and verified Part B standalone.
- **2026-12-24 05:02:39Z--05:59:30Z:** Iterative development and testing of Modules A1--A5: A5 initial run (`05:02:39Z`, 42 even-cell failures), A4 initial probe (`05:05:37Z`), A5 second run (`05:14:27Z`), A4 second probe (`05:17:04Z`), A5 third run (`05:49:48Z`, 0 failures across 736 odd and 652 even cells), and A4 third probe (`05:59:30Z`).
- **2026-12-24 06:15:52Z:** Generated the quantized Part A polynomial certificate (`p_bits = 28`, 20 $P_K$ slabs covering $[130, 2640]$), later merged with the Part B certificate into `certificate.json` (3580963 bytes).
- **2026-12-24 07:16:30Z:** Verified the low-$B$ Mode 1 A4 slabs down to $B = 130$ (`[130, 134]` tightest, below $c_m = 0.0705$).
- **2026-12-24 08:17Z--2026-12-25 00:41Z:** Work paused and resumed on 2026-12-25 at 00:41Z; checked issue `#2388` metadata at `00:41:42Z` (open, `type:problem`, `accepted`, 2 comments).
- **2026-12-25 00:45:17Z:** Assembled the first standalone `verify.py` (568650 bytes, SHA-256 `54a92c699905cf99cf07075a856ba248b0696c27718edee1f8363a16d6b5b9fc`) and `certificate.json`.
- **2026-12-25 00:47:41Z--01:14:25Z:** Ran the first full verification on that pre-patch `verify.py` with `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error -O verify.py --jobs 2`. Result: exit code `0`, `VERIFIED`, 93 lines (16090 bytes), 0 bytes stderr, elapsed `26:43.74`, user `3070.96s`, sys `18.30s`, `192%` CPU, max RSS `1150372` KB.
- **2026-12-25 ~01:45Z:** Completed a line-by-line review of `verify.py` for `arb` interval-arithmetic soundness and rebuilt the final `verify.py` (570548 bytes, 12436 lines, 183 top-level definitions, SHA-256 `6e774ed7da91a0d6970b9129c78037997379c188979396dc1670819b8d5425cd`) with the seven hardening edits recorded in Section 4. Verified `--selftest` (32 checks) under `env -i` with `-O` (`--prec 192`) and without `-O` (`--prec 128` and `--prec 192`): `SELFTEST OK`, 0 bytes stderr, byte-identical `-O` vs non-`-O` output; `--extra` returned exit code `2` and `--help` returned exit code `0`.
- **2026-12-25 02:15:48Z--02:16:49Z:** Ran an independent external audit script (kept outside the package) covering static AST checks, independent `sympy`/`mpmath`/`arb` formula checks, CLI tests, and negative mutation tests on the final `verify.py` (details in Section 5). All checks passed.
- **2026-12-25 02:16:49Z--02:40:25Z:** Ran the official full verification on the final `verify.py` producing `check_output.txt`:
  `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error -O verify.py --jobs 2 > check_output.txt`.
  Result: exit code `0`, `VERIFIED`, 93 lines (16090 bytes), 0 bytes stderr, elapsed `23:36.15`, user `2759.06s`, sys `15.40s`, `195%` CPU, max RSS `1153976` KB. Compared against the pre-patch `00:47:41Z` output, `diff -u` showed only the single expected change `[selftest] OK (26 checks)` to `[selftest] OK (32 checks)`.
- **2026-12-25 02:53:16Z:** Re-checked Physics Commons tracker metadata (read-only): issue `#2388` remains `open` with labels `type:problem`, `accepted`, 2 comments (last updated `2026-12-17T18:49:00Z`). Only the two earlier closed issues `#2663` and `#2927` matched `90239 in:title`; no new PC-90239 submissions appeared in the `magnetic rectangle` search or the 15 most recent issues (`#7166`--`#7180`).
- **2026-12-25 04:39Z--05:12Z (internal review revision):** Starting from the superseded draft (`verify.py` SHA-256 `6e774ed7da91a0d6970b9129c78037997379c188979396dc1670819b8d5425cd`, `certificate.json` kept byte-identical), applied the following fixes from internal review:
  - In `verify.py` (`mp_bounds_on_nu`, unbounded `is_inf` branch, `nu_c in [4, inf)`), fixed the `X_4` sub-tail of `t2_int` from `(2 / (pi * pi)) * (-nu_lo / (4 * kappa)).exp() * (rn_t2 * rn_t2)` to `(4 / (pi * pi)) * (-nu_lo / (4 * kappa)).exp() * (rn_t2 * rn_t2 * rn_t2)` (restoring the factor `2 * rn_t2` from `int_0^inf x^2 e^{-x/rn_t2} dx = 2 rn_t2^3`), confirmed no analogous missing factor in the remaining `is_inf` tails, and documented the `X_4` sub-tail formula and monotonicity condition (`nu_lo > 24 * kappa > 12 * kappa`) in `PROOF.md`.
  - In `verify.py`, updated stale `s_b = 0.15` comments in `_compute_D_bounds` to `0.158` and removed the unreachable `elif B_b is not None and B_a < arb(2000)` branch; clarified the `q_h = q_0 - 1` (`B >= 1`) comments in `verify_a4_mp_slab`; added a `BaseException` handler to `_run_a4_batch` matching `_child_part_b` (verified via a synthetic `ZeroDivisionError` test). Kept `dp` and `dm` in `_build_a5_group_geom` as full ball enclosures (not `.upper()`), because they enter the denominator of `jc = c2v / (dp * dm)`, which supplies both `jc.lower()` and `jc.upper()`.
  - In `PROOF.md` (and `README.md` for reference metadata), replaced the overstated `C^infty` / smooth-up-to-boundary wording for `ell = log W_0` and `S_0` with `C^1(T)` / continuous on the closed disk with `H^1(T)` boundary trace (justifying this from Lemmas 4.2(3), 4.3, and 4.4); corrected the two intermediate derivative signs in Lemma 2.2; clarified that A5 checks `lhs_od < gain_od` (recording `max_odd = max(lhs_od / gain_od)`); changed `<` to `<=` at `n = 0` in `|partial_delta^2 P_n| <= 4n^2 <= 2n(2n+1)`; cited local `W^{2,q}` boundary regularity (`q > 2`) and Sobolev embedding in Lemma 4.3; and clarified that `[3, ref. 12]` supplies the journal/article metadata for `[1]` while `[4]` supplies the DOI. Updated `verify.py` line/byte/digest stats, module line map, and the `M3b [4, inf]` table entry.
  - Verified the revised `verify.py` (12439 lines, 570751 bytes, 183 top-level definitions, `assert = 0`, `__debug__ = 0`, float literals `= 0`, `!=` nodes `= 3`): `--selftest` (32 checks) passed byte-identically with and without `-O` (0 bytes stderr); `--extra` exited with code `2` in both modes; targeted `verify_a4_mp_slab` check on `nu_c in [4, inf)` passed (`tot/B = [0.0341160 +/- 2.73e-8] < 0.0705`).
  - Re-ran full verification concurrently with `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -I -B -W error [-O] verify.py --jobs 3` (`04:49:49Z`--`05:12:32Z`): both `-O` (`22:40.39`, user `3263.48s`, sys `29.40s`, `242%` CPU, max RSS `1460392` KB) and non-`-O` (`22:43.25`, user `3283.90s`, sys `30.83s`, `243%` CPU, max RSS `1463000` KB) exited with code `0`, `0` bytes stderr, and byte-identical stdout (93 lines, 16090 bytes, ending in `VERIFIED`), saved to `check_output.txt`. Diff against the superseded draft's `check_output.txt` showed only line 89 (`[A4-M3b] nu_c=[4,inf]`: `tot/B=[0.0341159 +/- 4.25e-8]` to `[0.0341160 +/- 2.73e-8]`, `lead=[0.034116 +/- 5.76e-8]` to `[0.034116 +/- 2.73e-8]`).

## 4. Defects Found and Fixed

### During initial development and standalone assembly
- **Interval-ball square roots:** Replaced bare `.max(arb(0)).sqrt()` calls (which can produce `nan` when a ball's midpoint is slightly negative or straddles zero) with `.upper().max(arb(0)).sqrt()` across all 22 occurrences.
- **Module A1-V endpoint rounding:** Applied `.upper()` to `te_b_in` and normalized comment punctuation and ASCII dashes.
- **Module A3-polya and A3-mp guards:** Tightened `ne_hi`, `not (a >= b)` three-valued `arb` comparisons, `mc_hi.max`, and `sig_K` in A3-polya; corrected `ua_lo`, `lam_c_0_hi`, and `B_0_hi`, and added `s2` `require` checks in A3-mp.
- **Module A4 `Sdiff_hi` factor:** Added the missing $\sqrt{2}$ factor on `rv3_hi` when bounding the $\pi$-periodic remainder $R_{V, > M_s, -}'$ in $L^2(Q_1, 2\,d\theta/\pi)$ by its full-circle $L^2(d\theta/(2\pi))$ norm.
- **Module A4 $\tau$-averaging:** Rewrote `_tau_weighted_sup` and `_tau_lin_sup` using exact summation by parts on the running-maximum envelope.
- **Module A5 and Part B tightening:** Switched A5 band/slab coverage predicates to exact `Fraction` arithmetic, fixed `r4h.upper()` and `s0_lo`, and refined the grid and polar $Z_{\mathrm{rat}}$ bounds to reduce 42 initial even-cell failures to 0. Tightened Part B blocked Cholesky checks, endpoint clamps, and the `Z0_min > 2` guard.
- **Standalone build and AST check:** Fixed a patch-match count for `fd_reg2_m` in the code-assembly script and replaced a quadratic AST scan with a linear scan.

### Final seven-edit hardening patch (after the `00:47:41Z` run)
1. **A4 `_int_lin_pos_exp`:** Fixed a potential 1-ulp negative-sliver / overlapping-endpoint issue when `au < 0` and `bu > 0` by taking exact endpoints `yal = ya.lower()`, `ybu = yb.upper()`, requiring `nl > 0 and yal >= 0 and ybu >= yal`, returning `0` when `ybu == yal` or `au + bu * ybu <= 0`, setting `y_lo = (-au / bu).lower()` and `ys = yal.max(y_lo)`, returning `0` if `ys >= ybu`, and otherwise bounding $(a_u + b_u y)_+ \le b_u (y - y_{\mathrm{lo}})$ via `(bu * (_iye(nl, ys, ybu) - y_lo * _ie(nl, ys, ybu))).max(arb(0)).upper()`; added `require(au >= 0)` in the remaining branch.
2. **A3-polya `_iye`:** Added `require(r > 0 and dy >= 0)`.
3. **A3-polya `_iy2e` and A4 `_iy2e_hi`:** Added `require(r > 0 and ya >= 0 and dy >= 0)`.
4. **A3-pk `_exp_moments_4`:** Added `require(x > 0)`.
5. **A3-mp `mp_bounds_on_nu` (unbounded `is_inf` branch, `I_in_x`):** Added `require(z_in <= x_cut)` (here $z_{\mathrm{in}} = 16 \le x_{\mathrm{cut}} = 40$) and passed `shift = kappa * arb(2).log()` to `int_exp_tail_x(x_cut, 1, ...)`.
6. **Documentation strings:** Updated the `build_V_t_table` docstring to match its returned keys and updated the module header exit-code description to include `SELFTEST OK` and exit code `2`.
7. **Self-test expansion:** Expanded `run_selftest` from 26 to 32 checks, covering `_int_lin_pos_exp` (exact `[0, 1]`, overlapping `yb = 1/3 +/- 10^{-10}`, and boundary `yb = 1/3`) and expected-failure checks for `_iye`, `_iy2e`, and `_exp_moments_4`.

## 5. Independent Audit Summary (Outside Package)

On the final `verify.py` (570548 bytes, 12436 lines, 183 top-level definitions):

- **Static AST scan:** `assert = 0`, `__debug__ = 0`, float literals `= 0`, bare integer true-divisions `= 0`, `open()` calls `= 1` (inside a `with` block), `!=` nodes `= 3` (all on `int` or `str`, none on `arb`), dynamic exponentiations `= 69` (all inspected: strictly positive `arb` bases or `int`), all constant powers inspected, all 22 `.max().sqrt()` calls guarded by `.upper().max(arb(0)).sqrt()`, only undefined name `__file__`.
- **Independent mathematical checks:** 438 `sympy`/`mpmath`/`arb` checks passed, including 21 adversarial 150-digit `mpmath` tests of `_int_lin_pos_exp`, the patched `mp_bounds_on_nu` on `[4, inf)` and `[21/20, 6/5]`, and `polya_bounds_on_B` on `[2640, 2760]`.
- **CLI checks:** 8 invalid-argument invocations returned exit code `2`; `--help` returned `0`; `--selftest` matched byte-for-byte between `-O` and non-`-O` with 0 bytes stderr.
- **Negative mutation and determinism checks:** 22 negative mutations (certificate and verifier perturbations) were all rejected under `-O` with 0 bytes stderr; forked execution and `w_cache` were verified deterministic.
- **Note on full non-`-O` and `--jobs 1` runs:** The recorded `check_output.txt` was generated with `-O --jobs 2`. Because `verify.py` has zero `assert` statements and zero `__debug__` references, `-O` does not alter any runtime check in `verify.py`; a full non-`-O` run is not bundled in `check_output.txt`, while `--selftest` was verified byte-identical with and without `-O`.

## 6. Abandoned and Superseded Approaches

- **Higher Part B cutoff ($B_0 = 160\text{--}200$) and one-level sine Schur complement:** One-level Schur complements were too weak/costly for moderate $B$, and pushing Part B past $B_0 = 130$ was unnecessary once Mode 1 A4 closed down to $B = 130$ with two-level Schur complements.
- **Higher Mode 1 / Mode 2 split ($B_1 = 3900$):** Lowered to $B_1 = 2640$ once Mode 2 Pólya bounds closed `[2640, 2760]` cleanly, saving roughly 200 seconds of verification time.
- **Uniform $m_q$ without $P_K$ at low $B$:** Too loose on $[130, 2640]$; replaced by certified polynomial approximations $P_K$ with angular integration by parts.
- **Pólya `M_hh`/`M_hl` bounds for $\nu_c \ge 1.0$:** Replaced by the Szegő outer function and Minkowski--Parseval method (Module A3-mp) for $B \ge 10^6$.
- **Unclamped projection $\tilde g_2 = (\mu_0 / I_\delta - 1) w_\delta g_0$:** Invalid when $I_\delta < I_0$; replaced by $\alpha = \min(1, I_0 / I_\delta) \in (0, 1]$.
- **Radial monotonicity $r \partial_r \tilde\phi_0 \le 0$:** Wrong sign near the corners; replaced by angular monotonicity $\partial_\alpha v_0^{(4)} \le 0$. Likewise, a 32-box $\alpha$-scan in `phi0_min_max_on_r` was replaced by evaluating at the extremal angle $\alpha = \pi$.
- **Unsigned cross-term, split `T_comb`, and `r_tau` in `St_hi`:** Putting `r_tau` into `St_hi` via `C_r_l2`, bounding the $Q_1$ cross-term without sign cancellation, and separating the two pieces of `T_comb` were all too loose near $B = 130$ and $B = 2640$; `r_tau` was moved signed into `D_lo`, $A^2 u_+^2$ was cancelled on $Q_1$, and `T_comb` was combined pointwise in $\beta$.
- **Riemann-sum `ra_boxes` for A5 `Z_rat` and A4 `T_rho`, and $(kw)^{18}/18! \cosh(kw)$ tail:** Replaced by polar $R_4$ grids with exact Gaussian integrals and tighter remainder bounds.
- **Three-term Legendre recurrence and earlier A1-extra helpers:** Replaced the three-term recurrence by direct stable Legendre-jet evaluation, and dropped superseded `compute_tight_tv_dv` and `closed_form_F_bounds` helpers in favor of the secondary two-corner potential $V$ and refined remainder $F_{\mathrm{rem}}$.
- **Physical-domain $R_a$ Cauchy kernel for A5:** Replaced by the parity-symmetrized Cauchy--Pompeiu kernel on the unit disk $\mathbb{D}$ after Schwarz--Christoffel pullback.
