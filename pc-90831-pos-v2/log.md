# Work Log — PC-90831 Revision 1 (Issue #7395)

All timestamps are UTC (`YYYY-MM-DDTHH:MM:SSZ`). Work was carried out by an AI agent using Python 3.13.18, NumPy 2.5.5, and SciPy 1.18.1 with single-threaded BLAS (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1`) and at most 2 CPU threads during exploration, evaluation, and verification (up to 4 single-threaded lock-sharing `make.py` workers during post-freeze generation of `aniso_104730.json`). All paths are relative.

## Consulted sources (with byte sizes and SHA-256)

1. **Problem proposal issue:** `OpenRSI-Foundation/physics-commons` #6839 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/6839`, proposer Jiewen Wang / `wjw12`, accepted as PC-90831 on `2026-12-24T23:47:22Z`, CC BY 4.0). Issue body text with an appended trailing newline: `13442` bytes, SHA-256 `0fb79c52bd1171e8914fea535cf9933bfc11c4fa043f0138d88ac5e36460779e` (raw JSON body ending in a single newline: `13441` bytes, SHA-256 `ed1033c2906cecf29e64c711005f3f010c1892a1a741db91d9717db2033cca4b`).
2. **Submission issue #7395 and intake review:** `https://github.com/OpenRSI-Foundation/physics-commons/issues/7395` (original body plus comments `8062837692` at `2026-12-25T09:55:25Z`, `8062838896` at `2026-12-25T09:55:28Z`, and `8071734976` / `pc-intake:revision-1` at `2026-12-25T17:00:19Z`). Saved JSON snapshot: `19313` bytes, SHA-256 `6959cb9a3e650e070b313fd3f43c989e5562b52fa6d15e23333a75bdb69b9314`.
3. **Pinned upstream repository:** `https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451` (commit `fba8c37811a07e0bbe3f1b5dad46887f76405451`, author Jiewen Wang / `wjw12`, 2026-12-24). No separate license file is present in the repository; the confirmation section of issue #6839 grants OpenRSI Foundation permission to archive and redistribute the pinned materials with text and data under CC BY 4.0 and code under Apache-2.0. Only the unmodified data files `dev.json`, `fresh.json`, and `aniso.json` are bundled here (plus `make.py`-generated datasets); no upstream code is copied or bundled.

   Files from commit `fba8c37811a07e0bbe3f1b5dad46887f76405451` opened or executed in this revision (14 files, hashed directly with SHA-256):

| file | bytes | SHA-256 |
|---|---:|---|
| `README.md` | 6510 | `8a8469aa1bb4c060e7055ad6842561a1b3b2488e8f86188382e1d43cb193f175` |
| `aniso.json` | 32969 | `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13` |
| `branch.txt` | 253 | `bae53f9685f5863b8da65b2bcbb742232918411d952fab8815c0dcbd61d80e6b` |
| `branch_map.py` | 4446 | `80db70c30e8d6f065802d7fde6a0b0c0ca1e3bf32677d78854750105c550aefc` |
| `branch_map.txt` | 1660 | `9bd7851ca27561202cdfcd6b573a80cc8ba5358b28f309f07f8210dd1f63b7ef` |
| `cluster.py` | 13911 | `a6e509b39a3802646c3570ede181c288beb329d499e554835237c99df5e3b7c6` |
| `dev.json` | 73758 | `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620` |
| `fresh.json` | 32959 | `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a` |
| `make.py` | 2289 | `7cf64551c70498e06acedd2542a1426940bc60c76b861668545d9470cb544cda` |
| `rules.py` | 3850 | `cf63f99c6238f851f7079c761f0313441800590c7ab53314c27f430c04d14004` |
| `scan_rules.py` | 4750 | `8a1e48a19ff0cbf01439561b698521edf8347cf3f6021092281fd7da69949fc2` |
| `scan_rules.txt` | 810 | `553fe9534577a5bfad7eef26fe45fc9552153e2fea25811f1b76c60468d14147` |
| `score.py` | 1709 | `210d08a36a8238ce8c068f6153622ee25407265e7f9e86945068a24f0eb995f4` |
| `transfer.py` | 3724 | `6bfceeff3fa0aef6c4e7b4a0aef3aeabd5852b124fe92827e950cb44a78c696c` |

4. **Prior #7395 pinned commit `3e19fc871007633135e42c07fa78d63c35a6aad6`** (6 opened files plus 2 license texts copied unmodified; its `dev.json`, `fresh.json`, and `aniso.json` are byte-identical to the upstream table above):

| file | bytes | SHA-256 |
|---|---:|---|
| `LICENSE-APACHE-2.0.txt` | 11358 | `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30` |
| `LICENSE-CC-BY-4.0.txt` | 18657 | `9ba9550ad48438d0836ddab3da480b3b69ffa0aac7b7878b5a0039e7ab429411` |
| `PROOF.md` | 43419 | `54fe65129d73997fae18cfd044713e35514df53e97f50cbd090956736c41fe79` |
| `README.md` | 7607 | `02acc5a1b1abf36fa86d6e69ca4bc913499ca487c458ba653ce047db22c58593` |
| `check_output.txt` | 2624 | `c026908240b08b665695de2fa0fab3842d6bc782ee66130f41c59cbac51d29e4` |
| `log.md` | 13526 | `e969575de609a5a9dddd5cd995531e9bd17d5b1d35c67331c25097db2d34ad28` |
| `rule.py` | 16557 | `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909` |
| `verify.py` | 23362 | `e5adf672bd8db194f58fd699fed3bffccca15683d0af0746fee0aa04b370bb52` |

5. **Physics Commons accepted-contributions index:** `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (fetched `2026-12-25T23:35:00Z`, `21580159` bytes, SHA-256 `a08e338f2ab47bd114645a871827ec814ff6442aecbbf6d6f7b805cc1f94df3e`). Only issues #7193 and #7206 are accepted for PC-90831 (both Grade B, partial-credit item 3 negative results on fixed-`(s, c)` mapped Padé); their full issue threads and materials were not opened in this revision (only their summary records in `commons_contributions.json` were read).

6. **Opened peer-reviewed literature** (fetched directly from `arxiv.org/abs/` and `arxiv.org/pdf/`, HTTP 200, paced 18 s apart, plus Crossref metadata and `filter=updates:` returning `total-results: 0` for all three DOIs):

| paper / DOI | fetched artifact | bytes | SHA-256 |
|---|---|---:|---|
| [SK19] `arXiv:1712.10001v4`, `10.1103/PhysRevB.100.121102` | `1712.10001_abs.html` | 41935 | `e37dd75a9772f7851b302d72fda54999f8a686f1c86f1aadb5c051b034a515aa` |
| [SK19] `arXiv:1712.10001v4` (6 pp.; pp. 3–4 page images inspected) | `1712.10001.pdf` | 683500 | `d2dfc768b2844d43f641f5b84f3a24746a2503d95fe56d51c7e53e5700227f4b` |
| [SK19] Crossref metadata | `cr_1712.10001.json` | 7452 | `c2f7897955883cd7d3cf4a6e461c1a36807201aed18bf71ec65df62f158e05c3` |
| [SK19] Crossref `filter=updates:` response (`total-results: 0`) | `cr_upd_1712.10001.json` | 187 | `6ec0a900b362c5149fd8a58cf16525b414923941dd1284fb1f8083a4e7d54c97` |
| [RSF20] `arXiv:2001.09133v1`, `10.1209/0295-5075/132/11001` | `2001.09133_abs.html` | 42326 | `65bdd23ac0c86fadb433f8d03b79766cefec732d1353998c37ee01c847e1210c` |
| [RSF20] `arXiv:2001.09133v1` (6 pp.; pp. 3–4 page images inspected) | `2001.09133.pdf` | 2134774 | `b82ac8aa1fd1cb60fe30c6cc77b7fe1124b772842406feea38fb7c4b74e77348` |
| [RSF20] Crossref metadata | `cr_2001.09133.json` | 13816 | `0b3f48f782a0ca99869e7d807b98e61154ffbfc4cf9804a754717fa30f39a7db` |
| [RSF20] Crossref `filter=updates:` response (`total-results: 0`) | `cr_upd_2001.09133.json` | 187 | `6ec0a900b362c5149fd8a58cf16525b414923941dd1284fb1f8083a4e7d54c97` |
| [SRF22] `arXiv:2110.05863v1`, `10.1103/PhysRevResearch.4.043201` | `2110.05863_abs.html` | 43599 | `119ec17afb81dd08bd087144a652975b8a9b1d182e2faf53d534d879d6896c03` |
| [SRF22] `arXiv:2110.05863v1` (23 pp.; pp. 11–13 page images inspected) | `2110.05863.pdf` | 1974401 | `ed467a5110e92fa48704f5bb1c6d493efb977a3609cdd449b1ee64ae29380181` |
| [SRF22] Crossref metadata | `cr_2110.05863.json` | 16293 | `81f4beb3ab08db7c0a4e3dd24ec58e5f9e2cde6f13d689c81aa436b088c24920` |
| [SRF22] Crossref `filter=updates:` response (`total-results: 0`) | `cr_upd_2110.05863.json` | 187 | `6ec0a900b362c5149fd8a58cf16525b414923941dd1284fb1f8083a4e7d54c97` |

   The preprint `arXiv:2604.16293` referenced in the motivation of issue #6839 was not opened, is not cited, and is not used.

## Chronological log (UTC)

### 2026-12-25T21:31:22Z — Setup and baseline inspection
- Read issue #7395 and its three intake comments: `pc-intake:revision-1` (`2026-12-25T17:00:19Z`, comment `8071734976`) reported that pinned `rule.py` (`36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909`) trained on `dev.json` `rect` scored `19/24` on 24 new random `tilt` instances (`t_y = 1`, `make.py` seed `81223150`), 1% noise average `86%`, all 5 misses in `d` (errors `20.2%` to `24.3%`, at `beta > 7`). Comment `8062838896` noted `needs-credit-info` (missing affiliation on contributor line 1).
- `2026-12-25T21:32:04Z`: Started single-threaded background generation of held-out/blind datasets with untouched upstream `make.py` (queue starting with `rand_81223150.json`, `rand_104729.json`, `aniso_104730.json`, followed by optional `224737`, `224738`, `350377`, `350378`), discarding per-instance parameter stdout and logging only completion counts and elapsed times.

### 2026-12-25T21:32:15Z — Diagnosis of baseline `rule.py` on `dev.json`, `fresh.json`, `aniso.json`
- Baseline `rule.py` (`s = +1` Koebe, `g = (d/c_0)^gamma`, `R_6(g)`, `N_d = 10`):
  - `dev.json` `rect -> tilt` (`gamma = -3.247619, f = 2.829859`): negative bias at `t' = -0.1`, high `beta` (`i=5`: `-0.220`, `i=6`: `-0.156`, `i=7`: `-0.181`, `i=8`: `-0.299`), positive bias at `t' = -0.3, beta = 4` (`i=19`: `+0.169`, `i=20`: `+0.170`), and strong high-order oscillation at `t' = -0.2, -0.3, beta = 6..8` (`i=24`: `+0.188`, `kappa_6 = 9.03`; `i=25`: `-0.133`; `i=26`: `-0.139`). Even self-fitted on `dev.json` `tilt` (`gamma = -3.774073, f = 3.055520`), `d` errors span `-0.211` to `+0.268`.
  - Partial sums of the Koebe series do not converge on `tilt`: at `i=8` (`-0.1, 8, 0.95`), terms grow monotonically (`+1, 0, +2.0, +3.9, +7.1, +14.9, +30.7, +58.2, +102.8, +175.5, +300.3`) past `g_exact(6) = 219.4`; at `i=17` (`-0.2, 8, 0.95`), `i=23` (`-0.3, 6, 0.95`), and `i=26` (`-0.3, 8, 0.95`), partial sums at orders 8 and 9 go negative (`NaN`) before a single large positive `w^10` term (`+127.6`, `+42.2`, `+111.2`) recovers a positive value.
  - Padé `[4/5]` and `[3/4]` pole inspection of `d`, `mu`, and `s` shows dominant complex-conjugate singularities near the imaginary axis with `|Im U_b|` scaling roughly as `1/beta` (`tilt`: `~1.8–2.1` at `beta=4`, `~1.2–1.4` at `beta=6`, `~0.9–1.1` at `beta=8`; `rect`: `~2.9` at `beta=4`, `~1.9–2.2` at `beta=6`, `~1.5–1.8` at `beta=8`), with `Re U_b` mostly in `[-0.9, +0.2]` (plus secondary poles at positive `Re U` near `t' = -0.1`).
  - Channel `q` on `dev.json` `rect -> tilt` had two misses at `t' = -0.1, n = 0.95` (`i=5`: `-0.234`, `i=8`: `-0.243`) and one on `aniso.json` `rect -> tilt` (`i=8`: `+0.238`), while `dev.json` `tilt -> rect` had worst `+0.173`.

### 2026-12-25T21:35:56Z–2026-12-25T23:17:00Z — Exploration strictly on `dev.json`, `fresh.json`, `aniso.json`
- Executed 4 diagnostic scripts (`diagnose.py`, `inspect_series.py`, `inspect_analytic.py`, `analyze_deep.py`) and 27 exploration scripts (`scan_1.py` through `scan_23.py`, `scan_24_q.py`, `scan_25.py`, `scan_25_clean.py`, `scan_25_fast.py`), all reading exclusively `dev.json`, `fresh.json`, and `aniso.json`. A grep across all pre-freeze Python scripts confirmed zero references to any held-out or blind dataset path or filename, and zero occurrences of `2027`, `31415`, `27182`, `81223150`, `104729`, `104730`, `224737`, `224738`, `350377`, or `350378`; the integer `2026` appears only as `default_rng(2026)` (the 15-subsample RNG seed inherited from commit `3e19fc8`'s `verify.py`) in `scan_25_clean.py`, `scan_25_fast.py`, and `prefreeze_test.py`.
- Key analytic finding: for the Koebe map (`s = +1`), the `branch.txt` branch points (`0.136340 + 2.020749i` on `rect`, `-0.146081 + 1.031281i` on `tilt`) give threshold `L(U_b) = 2 rho_b^2 / (rho_b + Re U_b)` equal to `3.7952` (`rect`) and `2.4230` (`tilt`), both below `U = 4` and `U = 6` (later proved in Lemma 2 to hold for every `c > 0`, not only as `c -> 0+`). The hyperbolic conformal map `U = c w / sqrt(1 - w^2)`, `w(U) = U / sqrt(U^2 + c^2)`, maps the open unit disk onto `Omega_c = {U : (Im U)^2 - (Re U)^2 < c^2 / 2}`, containing the entire real axis and excluding those branch points whenever `c <= sqrt(2 (y_b^2 - x_b^2))` (`2.8513` on `rect`, `1.4437` on `tilt`), with `dist(0, dOmega_c) = c / sqrt(2)` (so `f <= sqrt(2)` places the imaginary-axis vertices on or inside `|U| <= R_10`).
- Rejected families (all screened strictly on `dev.json`, `fresh.json`, `aniso.json`):
  - Plain conformal polynomials without prefactor or exponential-inverse transform (`imag`, `sqrt2`, `strip`, `cut3`, `cut4`); `mu`-reversion (plain Padé and hyperbolic); Borel-conformal, conformal-Padé, Cesàro, full/even Padé of `d^gamma`, Borel-Padé, Levin/Weniger, Dlog-Padé, self-similar factor, shifted-imaginary Padé, and Mittag-Leffler/Lindelöf/Gaussian/Le Roy summations.
  - `sec15`, `euler`, and `koebe` with prefactor; `keep-g2`; asymmetric maps `w / ((1 - w)^a (1 + w)^b)`; `(1 - w)^{-alpha}` on `d`; two-scale `c_pref != c_map`; Padé-in-`w` of `h(w)` (spurious poles); split even/odd `(k_e, k_o)` and `(f_e, f_o)`; floor transform `a_s = (a - eta) / (1 - eta)`; 3-parameter prefactor variants (superseded by the 2-parameter dimensionless rule).
  - Non-overlapping amplitude scalings (`1 / q_0` on `q`, `d_0 * R_10(a)` on `d`), rejected for Condition 2 separation risk.
  - Channel `q` alternatives `gamma = 0` with `(1 - w)^alpha`, `gamma = -3` with `(1 - w^2)^alpha` (denominator sign-change/`NaN` risk), and `gamma = -2` with `(1 - w)^alpha` (smaller minimum denominator `0.292` than `gamma = -1`).
  - Adding a `0.01` first-order noise-sensitivity penalty to `train()` (`scan_25.py`): pushed the `rect` fit into a high-`p_0`, low-`f` basin (for example `(0.1898, 0.516)`, `64/102`, worst `0.725`, and `(1.2506, 0.469)`, `63/102`, worst `0.790`); pure unweighted RMS log error at `U = 6` and `U = 4` removes any noise-penalty literal while achieving `99%`–`100%` under 1% noise on all three official files.
  - Minor script issues: `scan_15.py` (360 s), `scan_16.py` (240 s), and `scan_25_clean.py` (300 s) timed out in unvectorized inner loops and were replaced by vectorized `scan_17.py`, `scan_18.py`, and `scan_25_fast.py`; a `SyntaxWarning` on an unescaped docstring in `scan_7.py` was avoided in `rule.py` via a raw docstring; an `f`-range cap in `analyze_deep.py` was adjusted in `scan_6.py`.
- Selected unified rule (`rule.py`), with all 7 integer orders/degrees `<= 10` chosen using the three official datasets only:
  - Channel `d`: `POWER_D = 2`, `LOW_SCALE_ORDER_D = 2`, `ASYMP_DEG_D = 3`, `ORDER_D = 9`, `SCALE_ORDER = 10`; `u = ((c_0 / d)^2 - 1) / 2`, `R_10(u)`, `rho_2(u) = 1 / R_2(u)`, `p = p_0 * U * rho_2(u)`, `g_p = (exp(p u) - 1) / p`, `c = f_d * R_10(u)`, prefactor `(sqrt(1 + (U/c)^2))^3 = (1 - w^2)^{-3/2}`, partial sum through `w^9`, inverted via `u_hat = log(1 + p V) / p`, `d_hat = c_0 / sqrt(1 + 2 u_hat)`.
  - Channel `q`: `POWER_Q = 1`, `ORDER_Q = 10`, `SCALE_ORDER = 10`; `a = q / c_0`, `b = 1 / a`, `c = f_q * R_10(a)`, `h(w) = (1 - w)^alpha b(U(w)) mod w^{11}`, `q_hat = c_0 (1 - w)^alpha / sum_{m=0}^{10} h_m w^m`.
  - Shared objective: `RMS(|log(hat/exact)| at U=6) + RMS(|log(hat/exact)| at U=4)` over `[0, 10] x [0.05, sqrt(2)]`.

### 2026-12-25T23:24:19Z–2026-12-25T23:29:00Z — Pre-freeze verification (official files only)
- `prefreeze_test.py` passed (`PREFREEZE_OK`, exit 0, `-B -W error`): exact dyadic `T_D` and `M_Q`, both-cluster training `0.874 s`, fitted `rect` `d = (0.05704125327492407, 0.7529861104762432)` (loss `0.025524`), `q = (0.2302353269838433, 0.8527257391689526)` (loss `0.017268`); fitted `tilt` `d = (0.06929797006398647, 0.6718139493193412)` (loss `0.181959`), `q = (0.12820457561620757, 0.8654961597166165)` (loss `0.083042`); permutation invariance `0.000e+00`; equivariance `7.65e-14` (`d`), `4.45e-14` (`q`); feature isolation `0.00e+00`; degenerate inputs plus 21,600 Gaussian noise draws (up to `sigma = 50`) with 0 warnings; `128x128` grid-doubling shift `6.189e-09`; barrier `(5, 1e6)` shift `0.000e+00`; 26 distinct AST numeric literals (170 occurrences).
- Untouched upstream `transfer.py ... noise` on the three official files (`102/102` clean):
  - `dev.json`: `rect -> tilt` `27/27` (`d 27, q 27`), within 3%: `0`, median `0.0928`, worst `0.174`, 1% noise `99%` (exact `2675/2700 = 99.07%`); `tilt -> rect` `27/27` (`d 27, q 27`), within 3%: `12`, median `0.0385`, worst `0.0876`, 1% noise `99%` (exact `2685/2700 = 99.44%`).
  - `fresh.json`: `rect -> tilt` `12/12` (`d 12, q 12`), within 3%: `1`, median `0.0858`, worst `0.144`, 1% noise `100%` (exact `1196/1200 = 99.67%`); `tilt -> rect` `12/12` (`d 12, q 12`), within 3%: `4`, median `0.0374`, worst `0.0668`, 1% noise `100%` (exact `1200/1200 = 100.00%`).
  - `aniso.json`: `rect -> tilt` `12/12` (`d 12, q 12`), within 3%: `1`, median `0.0818`, worst `0.139`, 1% noise `99%` (exact `1193/1200 = 99.42%`); `tilt -> rect` `12/12` (`d 12, q 12`), within 3%: `11`, median `0.0198`, worst `0.0389`, 1% noise `100%` (exact `1200/1200 = 100.00%`).

### 2026-12-25T23:32:49Z — Freeze of `rule.py` (prior to opening any held-out or blind file)
- Copied `rule.py` to read-only `rule_frozen_v1.py` (mode `0444`) at `2026-12-25T23:32:49Z` (mtime `2026-12-25T23:32:49.95Z`); recorded in the working log at `2026-12-25T23:33:26Z` (mtime `2026-12-25T23:33:26.06Z`).
- Size: `531` lines, `21565` bytes; SHA-256: `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`.
- Zero held-out or blind JSON files had been opened, read, or evaluated prior to this freeze. Background generator `w1` was at `40/48` on `rand_81223150.json` as of `2026-12-25T23:30:41Z`. No edit was ever made to `rule.py` after this timestamp.

### 2026-12-25T23:34:14Z–2026-12-25T23:42:21Z — Single-shot evaluation on four retrospective prior-submission held-out sets (seeds 2026, 2027, 31415, 27182)
- These four datasets originated in the initial #7395 submission (not newly generated for this revision) and remained unopened during this revision until `2026-12-25T23:34:14Z` (strictly after the freeze). Verified SHA-256 digests of `blind_rand24.json`, `blind_aniso24.json`, `ref_rand24.json`, `ref_aniso24.json`, and `u8_fresh_aniso.json` (listed in the final digest table below).
- Untouched upstream `transfer.py ... noise` (`2026-12-25T23:34:14Z`–`2026-12-25T23:41:34Z`) and exact 100-draw counts (`score.py` `default_rng(6)`, zero `NaN`s):
  - `blind_rand24.json` (seed `2026`): `rect -> tilt` `24/24` (`d 24, q 24`), `<=3%`: `2`, med `0.0807`, worst `0.1567`, 1% noise `2400/2400` (`24.00/24`, printed `100%`), `U=4` `24/24`; `tilt -> rect` `24/24` (`d 24, q 24`), `<=3%`: `5`, med `0.0411`, worst `0.0765`, 1% noise `2400/2400` (`24.00/24`, printed `100%`), `U=4` `24/24`.
  - `blind_aniso24.json` (seed `2027`): `rect -> tilt` `22/24` (`d 22, q 24`), `<=3%`: `3`, med `0.0859`, worst `0.2702`, 1% noise `2226/2400` (`22.26/24`, `92.75%`, printed `93%`), `U=4` `24/24`; `tilt -> rect` `24/24` (`d 24, q 24`), `<=3%`: `19`, med `0.0211`, worst `0.0619`, 1% noise `2400/2400` (`24.00/24`, printed `100%`), `U=4` `24/24`.
  - `ref_rand24.json` (seed `31415`): `rect -> tilt` `24/24` (`d 24, q 24`), `<=3%`: `1`, med `0.0933`, worst `0.1498`, 1% noise `2399/2400` (`23.99/24`, `99.96%`, printed `100%`), `U=4` `24/24`; `tilt -> rect` `24/24` (`d 24, q 24`), `<=3%`: `10`, med `0.0322`, worst `0.0692`, 1% noise `2400/2400` (`24.00/24`, printed `100%`), `U=4` `24/24`.
  - `ref_aniso24.json` (seed `27182`): `rect -> tilt` `22/24` (`d 22, q 24`), `<=3%`: `1`, med `0.0912`, worst `0.3379`, 1% noise `2131/2400` (`21.31/24`, `88.79%`, printed `89%`), `U=4` `24/24`; `tilt -> rect` `24/24` (`d 24, q 24`), `<=3%`: `20`, med `0.0206`, worst `0.0475`, 1% noise `2400/2400` (`24.00/24`, printed `100%`), `U=4` `24/24`.
- Combined across the four retrospective sets: `188/192` (`97.92%`) clean at `U = 6` (`d 188/192, q 192/192`), `192/192` at `U = 4`. All 4 misses are in `d` on anisotropic `rect -> tilt` at `t_y in [0.705, 0.752]`, `beta in [6.696, 7.779]`, `t' in [-0.197, -0.151]`: seed `2027` `i=8` (`+0.27016`), `i=9` (`+0.21944`); seed `27182` `i=4` (`+0.33790`), `i=1` (`+0.27440`).
- Unseen `U = 8` diagnostic (not claimed): `fresh.json` `r->t` `6/12` (`d 6, q 12`), `t->r` `12/12`; `aniso.json` `r->t` `3/12` (`d 3, q 10`), `t->r` `12/12`; `blind_rand24.json` `r->t` `17/24` (`d 17, q 24`), `t->r` `24/24`; `blind_aniso24.json` `r->t` `14/24` (`d 14, q 20`), `t->r` `24/24`.

### 2026-12-25T23:34:43Z–2026-12-25T23:38:30Z — Bibliography and prior-art registry checks
- Fetched arXiv `/abs/` and `/pdf/` for [SK19], [RSF20], and [SRF22] (paced 18 s apart) and Crossref metadata plus `filter=updates:` (`0` updates/errata for all three DOIs); visually inspected rendered PDF pages for cited equations and section headings (catching that `arXiv:2110.05863v1` p. 13 "High-order expansions and resummation" is Sec. IV C, not IV D).
- Checked `commons_contributions.json` (only #7193 and #7206 accepted for PC-90831; zero accepted positive solutions), Palomar Registry (API queries `Hubbard resummation` and `PC-90831`: 0 entries; `recent.json`: no relevant entry), Zenodo (`Hubbard AND resummation AND pair`: 0; `"PC-90831"`: 0), AIRR index (no relevant hit; one numeric substring `0.056090831` in an unrelated SU(4) entry), `mathpreprints.org/sitemap.xml` (2 unrelated Hubbard Lean posts), `hexagonmath.org/sitemap.xml`, `aixiv.online/sitemap.xml`, and web search (no hits for PC-90831 or Hubbard pair-response resummation). Also checked `lefttosolve.com` via web search at `2026-12-26T00:20:00Z` (no relevant hit).

### 2026-12-25T23:51:01Z–2026-12-25T23:54:43Z — Single-shot evaluation on reviewer's revision-1 seed `81223150`
- `rand_81223150.json` (`make.py ... random 81223150 24`) completed at `2026-12-25T23:51:01Z` (18 min after the `23:32:49Z` freeze; a second single-threaded worker `w2` assisted from `23:44:56Z` to `23:50:47Z` and was paused during evaluation to keep at most 2 CPU threads): `65762` bytes, SHA-256 `a79cc09629f99b6ab32b37d9602b25eacb0b6743867f30bd7032219f20079f29` (set mode `0444`).
- Untouched upstream `transfer.py ... noise` on prior commit `3e19fc8` `rule.py` (exact reproduction of `pc-intake:revision-1`):
  - `rect -> tilt`: `19/24` (`d 19, q 24`), `<=3%`: `1`, med `0.116`, worst `0.243`, 1% noise `86%` (`beta > 7`: `4/9`; 5 misses all in `d`: `i=15` `+0.24300`, `i=1` `+0.24053`, `i=8` `+0.22641`, `i=12` `+0.21071`, `i=17` `-0.20198`, all `beta in [7.077, 7.938]`).
  - `tilt -> rect`: `24/24`, `<=3%`: `0`, med `0.0889`, worst `0.151`, 1% noise `99%`.
- Untouched upstream `transfer.py ... noise` on frozen `rule.py` (`a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`):
  - `rect -> tilt`: `24/24` (`d 24, q 24`), `<=3%`: `2` (`d 8, q 6`), med `0.0804`, worst `0.1365` (`d 0.1352, q 0.1365`), `beta > 7`: `9/9` (worst `d 0.1193, q 0.1365`), 1% noise `2399/2400` (`99.96%`, `23.99/24`, `d 2399, q 2400`, printed `100%`, 0 `NaN`); `U = 4`: `23/24` (`d 23, q 24`, worst `0.2045`).
  - `tilt -> rect`: `24/24` (`d 24, q 24`), `<=3%`: `8` (`d 24, q 8`), med `0.0358`, worst `0.0669` (`d 0.0257, q 0.0669`), `beta > 7`: `7/7`, 1% noise `2400/2400` (`100.00%`, `24.00/24`, printed `100%`, 0 `NaN`); `U = 4`: `24/24` (worst `0.0144`).

### 2026-12-26T00:00:00Z–2026-12-26T00:24:00Z — Verifier dry run and documentation drafting
- Drafted `PROOF.md`, `README.md`, `verify.py`, and `issue_draft.md` while `rand_104729.json` and `aniso_104730.json` generated (second worker restarted at `2026-12-26T00:09:57Z` covering only `rand_104729.json` and `aniso_104730.json`).
- First `verify.py` dry run caught a `1.1e-14` relative error on the synthetic `R_10 = 1e-100` check from `exp(log(1e-100))` rounding (`|log(1e-100)| * 0.5 ulp ~ 2.5e-14`); relaxed the `1e-100`/`1e100` tolerance in `verify.py` from `1e-14` to `1e-13` (keeping `1e-14` for `25.0`; `rule.py` untouched). Second dry run passed all 5 stages (`VERIFIED`, `420.71 s`, `119,208 KB` max RSS) on the 5 completed 24-per-cluster datasets.
- Tightened `PROOF.md` and `README.md` documentation: noted both `3.7952` and `2.4230` lie below `U_0 = 4` and `U_0 = 6`; explicitly stated all 7 integer orders/degrees `<= 10` were selected on the three official files only; clarified that `p = p_0 U / R_2(u)` is not uniquely forced by coupling-scale equivariance (constant `p = p_0` is also equivariant); stated non-monotonicity and `d_hat(c; U_n) -> c_0` (with `V(U) = O(U^{11})`) explicitly; separated dataset provenance into retrospective prior-submission held-out sets (`2026`, `2027`, `31415`, `27182`), reviewer's revision-1 seed (`81223150`), and newly generated post-freeze blind sets (`104729`, `104730`); and documented `score.py`'s fixed `seed = 6`, shared per-draw factor vectors, and `4.0%` rounding.

### 2026-12-26T01:30:40Z–2026-12-26T02:59:12Z — Completion of newly generated post-freeze blind sets (`104729`, `104730`)
- `2026-12-26T01:30:40Z`–`2026-12-26T01:30:41Z`: Started two additional `nice -n 15` single-threaded lock-sharing `make.py` workers (`w3`, `w4`) on `aniso_104730.json` only, after verifying local `ext4` storage and per-part `fcntl.flock(LOCK_EX | LOCK_NB)` locking in `make.py`.
- `rand_104729.json` (`make.py ... random 104729 24`) completed at `2026-12-26T02:06:43Z`: `50` lines, `65802` bytes, SHA-256 `75a67e4e2f9516fe02ddccc9e775c3463866ad565a5768250caa4cc270b0f983` (max `|density_residual|` `1.366e-13`).
- `aniso_104730.json` (`make.py ... anisotropic 104730 24`) completed at `2026-12-26T02:58:35Z`: `50` lines, `66020` bytes, SHA-256 `48a6c92ebf0b81520ee03fd944dd5ba1ac21ea089089a41efd3a97669d4483fa` (max `|density_residual|` `9.252e-14`).
- `2026-12-26T02:59:12Z`: Stopped `w1` cleanly before any `rand_224737` instance completed (`0` `.json` files in `rand_224737.parts`); confirmed all four workers `w1`–`w4` exited and all four stderr logs were `0` bytes. Re-ran single-process `make.py` reassembly on both `rand_104729.json` and `aniso_104730.json` (both SHA-256 digests matched identically before and after, ruling out any final-write race), verified 48 instances (`24` `rect`, `24` `tilt`) and zero duplicate JSON keys, set mode `0444`, and re-verified `rule_frozen_v1.py` SHA-256 `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`.

### 2026-12-26T02:59:30Z–2026-12-26T03:03:20Z — Single-shot blind evaluation on `rand_104729.json` and `aniso_104730.json` and auxiliary diagnostics
- `rand_104729.json` (seed `104729`, newly generated post-freeze blind, zero `NaN`s):
  - `rect -> tilt`: `24/24` (`d 24, q 24`), `<=3%`: `3` (`d 10, q 6`), med `0.0754` (`d 0.0339, q 0.0630`), worst `0.1670` (`d 0.1551, q 0.1670`), `beta > 7`: `8/8` (worst `d 0.1296, q 0.1670`), 1% noise `2388/2400` (`99.50%`, `23.88/24`, `d 2396, q 2392`, printed `100%`); `U = 4`: `24/24` (worst `0.1893`).
  - `tilt -> rect`: `24/24` (`d 24, q 24`), `<=3%`: `9` (`d 23, q 9`), med `0.0342` (`d 0.0104, q 0.0342`), worst `0.0744` (`d 0.0338, q 0.0744`), `beta > 7`: `4/4` (worst `d 0.0338, q 0.0744`), 1% noise `2397/2400` (`99.88%`, `23.97/24`, `d 2397, q 2400`, printed `100%`); `U = 4`: `24/24` (worst `0.0170`).
- `aniso_104730.json` (seed `104730`, newly generated post-freeze blind, zero `NaN`s):
  - `rect -> tilt`: `23/24` (`d 23, q 24`), `<=3%`: `1` (`d 7, q 6`), med `0.0766` (`d 0.0527, q 0.0502`), worst `0.2205` (`d 0.2205, q 0.1536`), `beta > 7`: `3/3` (worst `d 0.1223, q 0.0872`), 1% noise `2328/2400` (`97.00%`, `23.28/24`, `d 2332, q 2396`, printed `97%`); `U = 4`: `24/24` (worst `0.1161`). Sole miss: `tilt[14]` (`t' = -0.153, beta = 6.759, n = 0.878, t_y = 0.776`), `d = +0.22045`, `q = +0.01587`.
  - `tilt -> rect`: `24/24` (`d 24, q 24`), `<=3%`: `22` (`d 24, q 22`), med `0.0174` (`d 0.0106, q 0.0151`), worst `0.0444` (`d 0.0270, q 0.0444`), `beta > 7`: `2/2` (worst `d 0.0153, q 0.0240`), 1% noise `2400/2400` (`100.00%`, `24.00/24`, `d 2400, q 2400`, printed `100%`); `U = 4`: `24/24` (worst `0.0160`).
- Pooled across all seven 24-per-cluster sets: `331/336` (`98.51%`; `d 331/336`, `q 336/336`) clean, `33068/33600` (`98.42%`; `d 33080/33600`, `q 33588/33600`) under 100-draw 1% noise (`14/14` clean and `14/14` noise bars cleared on the first draw), and `335/336` (`99.70%`) at `U = 4` (sole miss: `rand_81223150.json` `tilt[7]`, `d = +0.20451`).
- Computed supplementary read-only diagnostics (`extra_ablations.py`, `rule.py` untouched): individual optimizer/precision-control invariance (`PROOF.md` Table 2b, `max |dtheta| <= 1.206e-08`, `max |dL| <= 1.388e-16`), fixed-parameter `u_1 = 0` inside `rho_2(u)` shift (`<= 1.381e-3` `rect`, `<= 4.250e-3` `tilt`) and AUROC, official-file refit ablations for constant `p = p_0`, `1/R_10(u)`, `POWER_D in {0, 1, 3}`, unnormalized `a^{-2} - 1`, `ASYMP_DEG_D in {0, 1, 2, 4}`, and `SCALE_ORDER in {6, 8, 9}` (Table 6), large-`U` turn-up of `d_hat(U)` on `[0.5, 200]` (`[7.00, 27.00]` `tilt`, `[20.00, 33.75]` `rect`), confirmation that all 32 `U = 8` `d` misses are positive overshoots, `min D(6) = 0.4545` across the 336 held-out/blind instances, and the 1,000-draw independent per-instance 1%-noise cross-check (`default_rng(42)`, clearing all `14/14` bars).

### 2026-12-26T03:02:13Z–2026-12-26T03:11:43Z — Verbatim upstream `transfer.py` runs
- Ran untouched upstream `transfer.py dev.json <dataset> rule.py noise` on all 10 bundled datasets (`dev.json`, `fresh.json`, `aniso.json`, `blind_rand24.json`, `blind_aniso24.json`, `ref_rand24.json`, `ref_aniso24.json`, `rand_81223150.json`, `rand_104729.json`, `aniso_104730.json`), plus the commit `3e19fc8` reproduction (`rule_3e19fc8.py`) on `rand_81223150.json`, and saved the verbatim stdout in `transfer_output.txt` (`64` lines, `4996` bytes).

### 2026-12-26T03:12:50Z–2026-12-26T03:39:33Z — Final isolated clean-directory verification
- Added `rand_104729.json` and `aniso_104730.json`, duplicate-key-rejecting JSON loading (`object_pairs_hook`), and an explicit zero-`NaN` check on all 1%-noise draws to `verify.py` (`1173` lines, `53010` bytes).
- Negative controls (isolated directory, `env -i`): `verify.py --extra` exited `2` with `0` bytes stdout (both `-I -B -W error` and `-I -B -O -W error`); 1-byte-appended `rule.py` and 1-bit-flipped `dev.json` each exited `1` with `0` bytes stderr and final line `NOT VERIFIED`.
- Bytecode equivalence: `compile(src, optimize=0) == compile(src, optimize=1)` and `compile(strip_doc(src), optimize=1) == compile(src, optimize=2)` both returned `True` for `rule.py` and `verify.py`.
- Three isolated clean-directory replays under `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1` (with `TMPDIR` set; 13 input files, zero extra files created, all exiting `0` with `0` bytes stderr and byte-identical stdout saved as `check_output.txt`, `54` lines, `6773` bytes, ending in `VERIFIED`):
  - `-I -B -W error`: `384.74 s` user, `7.25 s` sys, `704.76 s` wall, `119,476 KB` max RSS.
  - `-I -B -O -W error`: `375.44 s` user, `7.02 s` sys, `753.58 s` wall, `120,080 KB` max RSS.
  - `-I -B -OO -W error`: `385.27 s` user, `7.07 s` sys, `707.98 s` wall, `112,108 KB` max RSS.
- Compiled all extracted LaTeX math with `pdflatex -interaction=nonstopmode -halt-on-error`: `PROOF.md` (`27` display, `1441` inline, `0` leftover `$`, exit `0`, `0` log issues) and `README.md` (`0` display, `64` inline, `0` leftover `$`, exit `0`, `0` log issues). Verified `0` non-reference 10-gram word overlaps of `PROOF.md` against the three arXiv PDFs and upstream `README.md`, and `0` 10-gram token overlaps of `rule.py` against all upstream Python files (`verify.py` shares only the standard 10-token import sequence `import sys` / `import numpy as np` / `from scipy.optimize import`). Confirmed `rule.py` is byte-identical to `rule_frozen_v1.py`.

## Final package sibling file digests

*(Omits `log.md` itself and `issue_draft.md`, which records the final SHA-256 of `log.md`.)*

| file | bytes | SHA-256 |
|---|---:|---|
| `LICENSE-APACHE-2.0.txt` | 11358 | `cfc7749b96f63bd31c3c42b5c471bf756814053e847c10f3eb003417bc523d30` |
| `LICENSE-CC-BY-4.0.txt` | 18657 | `9ba9550ad48438d0836ddab3da480b3b69ffa0aac7b7878b5a0039e7ab429411` |
| `PROOF.md` | 113891 | `be3964a774472761988b13d5bae625ae64c409cc7f8265b09c7f8cda3f292902` |
| `README.md` | 14253 | `ab72118498392f3624700f35126d29758d0187bee944f12ffad6b533ca2de1ae` |
| `aniso.json` | 32969 | `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13` |
| `aniso_104730.json` | 66020 | `48a6c92ebf0b81520ee03fd944dd5ba1ac21ea089089a41efd3a97669d4483fa` |
| `blind_aniso24.json` | 71202 | `6af3ced34d5a6fdae5f3eef97425149001ab970705f1297f1d02ff6505e21281` |
| `blind_rand24.json` | 71012 | `f98ac58d5aa1115b51f006cc04c2cdb2080a5745c1ec2cee69834b26c33d5817` |
| `check_output.txt` | 6773 | `a31e509b6cc2fb042dafa13af2cb00d3607a63767a03f9e85b11299b87ae77fd` |
| `dev.json` | 73758 | `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620` |
| `fresh.json` | 32959 | `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a` |
| `rand_104729.json` | 65802 | `75a67e4e2f9516fe02ddccc9e775c3463866ad565a5768250caa4cc270b0f983` |
| `rand_81223150.json` | 65762 | `a79cc09629f99b6ab32b37d9602b25eacb0b6743867f30bd7032219f20079f29` |
| `ref_aniso24.json` | 65849 | `fe7eb9f4890f40196a3a6fb915be0365200e24436780026a40696d97fb954606` |
| `ref_rand24.json` | 65688 | `7de2a17e2c5fb4ef3b845313a6a7dd65c15271fcf3e255f33cafc6eff922caf3` |
| `rule.py` | 21565 | `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf` |
| `transfer_output.txt` | 4996 | `e68eac6c8d4aa5ecc707013d21d394998f35d393baa353fbb4878bc6f3bb14b0` |
| `u8_fresh_aniso.json` | 11584 | `b8ac84e774b6587015286f4174320482e5206f6a7fb078362e86cac1ac246422` |
| `verify.py` | 53010 | `a803f67091109a1fe77cb3bf565854257c7ee249b93ec2a8fd2c42ce15dfece8` |
