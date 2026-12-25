# Work Log — PC-90831 (Transferable Conformal-Map Resummation Rule)

All timestamps are UTC on 2026-12-25. Work was carried out by an AI agent using Python 3.13.18, NumPy 2.5.5, and SciPy 1.18.1 with `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` and at most 2 processes.

## Consulted sources (with byte sizes and SHA-256)

1. Problem issue `OpenRSI-Foundation/physics-commons` #6839 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/6839`, accepted as PC-90831 on 2026-12-24T23:47:22Z; 2 automated/maintainer intake comments, no scope changes). Issue body text: `13442` bytes, SHA-256 `0fb79c52bd1171e8914fea535cf9933bfc11c4fa043f0138d88ac5e36460779e`.
2. Pinned upstream repository `https://github.com/wjw12/openrsi-series-resummation` at commit `fba8c37811a07e0bbe3f1b5dad46887f76405451` (single commit, `Problem materials`, author Jiewen Wang / `wjw12`, 2026-12-24). No separate license file is present in the repository; the confirmation section of issue #6839 specifies CC BY 4.0 for text and data and Apache-2.0 for code when archived/redistributed by OpenRSI Foundation. Only the unmodified data files `dev.json`, `fresh.json`, and `aniso.json` are bundled here; no upstream code is copied or adapted.

Opened files from commit `fba8c37811a07e0bbe3f1b5dad46887f76405451`:

| file | bytes | SHA-256 |
|---|---:|---|
| `README.md` | 6510 | `8a8469aa1bb4c060e7055ad6842561a1b3b2488e8f86188382e1d43cb193f175` |
| `aniso.json` | 32969 | `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13` |
| `branch.py` | 1610 | `1e0e6ce32369d8be762b916cd6837682d51e394a29fde738bd1cb74b1a072661` |
| `branch.txt` | 253 | `bae53f9685f5863b8da65b2bcbb742232918411d952fab8815c0dcbd61d80e6b` |
| `branch_map.py` | 4446 | `80db70c30e8d6f065802d7fde6a0b0c0ca1e3bf32677d78854750105c550aefc` |
| `branch_map.txt` | 1660 | `9bd7851ca27561202cdfcd6b573a80cc8ba5358b28f309f07f8210dd1f63b7ef` |
| `check_dev.txt` | 932 | `a2462418f0b53f35257f6fb059d6c810cfcece6f2faa3e98e5f562ede89d2ecd` |
| `cluster.py` | 13911 | `a6e509b39a3802646c3570ede181c288beb329d499e554835237c99df5e3b7c6` |
| `dev.json` | 73758 | `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620` |
| `fresh.json` | 32959 | `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a` |
| `linear.py` | 1180 | `6fcdd67807fc5f84d75f86a53793fff637ebfccccb9c2b10d91c6627940b36a3` |
| `log.md` | 3523 | `7472928b468dcae0e2ab89c2903d37c25edadea0b4303055eebc70a71f25e1e8` |
| `make.py` | 2289 | `7cf64551c70498e06acedd2542a1426940bc60c76b861668545d9470cb544cda` |
| `mapped_pade.py` | 2320 | `0e6d1ce4780c2ee5889bf0e0958bbfc5b773def477f8abf2572fd6f4e62303b0` |
| `mapped_pade.txt` | 298 | `f6f601855f84c19d1e3b89a17e534e7ba5f62d2bd154a198db1f878335e32abc` |
| `passcount.py` | 1295 | `abb9cb290cfc2f4223f9b5d2e8a12d18e643dcbc0dc396a9c0f70dc385241848` |
| `passcount_dev.txt` | 107 | `da8a9b91ad662550c0574b92ec681b7146756ce80eebbec18eb26d89f5e96df1` |
| `quadratic_scan.py` | 687 | `d49d69d8236bfe124a6460017360e0db569e66b1e5285a1710aedf672c3a0c7e` |
| `quadratic_scan.txt` | 262 | `d9b7f70612a950f134c77da142a56580b3cdbea9b156ef68254ca344fcd33004` |
| `rules.py` | 3850 | `cf63f99c6238f851f7079c761f0313441800590c7ab53314c27f430c04d14004` |
| `scan_rules.py` | 4750 | `8a1e48a19ff0cbf01439561b698521edf8347cf3f6021092281fd7da69949fc2` |
| `scan_rules.txt` | 810 | `553fe9534577a5bfad7eef26fe45fc9552153e2fea25811f1b76c60468d14147` |
| `score.py` | 1709 | `210d08a36a8238ce8c068f6153622ee25407265e7f9e86945068a24f0eb995f4` |
| `score_dev.txt` | 6122 | `b45e3f3a68bfb5161776f2aae4f0b786b96048e044d9f824e58d7ea0cb6a9e5f` |
| `trace/excerpts.md` | 2958 | `0ca3cacc2692ab1e08a26a07de106150c6b3cc3180fb4bb4f51d2f75fd4b5b57` |
| `transfer.py` | 3724 | `6bfceeff3fa0aef6c4e7b4a0aef3aeabd5852b124fe92827e950cb44a78c696c` |

Note: all 26 opened files from commit `fba8c37811a07e0bbe3f1b5dad46887f76405451` were hashed directly with `sha256sum`.

3. Opened peer-reviewed Hubbard literature (fetched via arXiv e-print source with spacing $\ge 15$ s; no PDF rendering used):

| paper | file | bytes | SHA-256 |
|---|---|---:|---|
| Šimkovic & Kozik, PRB 100, 121102 (2019), `arXiv:1712.10001` | `1712.10001.src` | 272104 | `1fe49757aa0b7a72406ac64f12c567b660b2053724a9b1fdb66d78a661c884b0` |
| Šimkovic & Kozik (2019) | `det.tex` | 30251 | `5a39fb847c476d69d5839aff192107bdcd2e49b64da3dfd19ef1576e0c4f137c` |
| Rossi, Šimkovic & Ferrero, EPL 132, 11001 (2020), `arXiv:2001.09133` | `2001.09133.src` | 6003345 | `2999950ad5f37f2d8a21ec31617c098c947a196627ccda3594eb9aa71b9520e5` |
| Rossi, Šimkovic & Ferrero (2020) | `ms.tex` | 2184 | `895f4454b6c565d28108a2583f1903b4fd9985d3070aa132467188f28c2ccbf3` |
| Rossi, Šimkovic & Ferrero (2020) | `abstract.tex` | 901 | `212aa6e8e0d99f85f5737f2fcf3f265282d9d262f681deb3890d0a91caad3b9d` |
| Rossi, Šimkovic & Ferrero (2020) | `paragraph_in_this_letter.tex` | 1419 | `879eda007373169370dd12cd03e39cd08b08c295e0fa7942b5a15d57e400a344` |
| Rossi, Šimkovic & Ferrero (2020) | `paragraph_hubbard_results.tex` | 3047 | `a7a9ef36e3259a77dc9c8bd82605755f71bb7b0889b25c2e47a57ad4b775b892` |
| Rossi, Šimkovic & Ferrero (2020) | `paragraph_conclusion.tex` | 1336 | `12046fc7714c346aeedc39951fe0bdd6d20ca1b06eb770f955c739d5931b593d` |
| Šimkovic, Rossi & Ferrero, PRR 4, 043201 (2022), `arXiv:2110.05863` | `2110.05863.src` | 1043832 | `3d0a0565b4ad27844b90e186e5be85bbb5f8433b5bcd9ffbe613e8b19e8138a0` |
| Šimkovic, Rossi & Ferrero (2022) | `main.tex` | 98829 | `e043d3be5af26fa400fe194be220855077864e4794fc64fedb5202bf590c15c4` |

The unrefereed preprint `arXiv:2604.16293` referenced in issue #6839 was not opened and is not cited.

## Chronological log (2026-12-25 UTC)

- **04:44–05:15 (Stage 1 exploration strictly on `dev.json`; `fresh.json` and `aniso.json` untouched)** — Systematically screened alternative resummation families on `dev.json` alone:
  - *Abandoned (all $\le 14/27$ on `tilt` channel `d`):* plain Padé of $d^\alpha$, series reversion in $\mu$/`s`/`q`, channel ratios `d/q` and `d*s^0.5` ($\le 11/27$); single-channel and fixed-$\mu$ integral/differential approximants on `d` ($\le 12/27$); conformal-Padé $[p/q]$ ($q \ge 1$) including Koebe $[9/1]$ ($\le 11/27$, spurious poles); Darboux $(1 - U/z_b)^{1/2}$ branch-point subtraction + Padé ($\le 7/27$); quadratic approximants on $1/d$, $\log d$, $d$ ($\le 8/27$); PMS/FAC zero-parameter conformal selection ($< 14/27$); free-$s$ 3-parameter conformal optimization (overfits `rect`, `9–15/27` `r->t`); scales $R$ computed from $1/d$, $d$, $\log d$, or $\lvert z_b(\mu) \rvert$ instead of $R_K(g)$ of the transformed series ($< 23/27$).
  - *Intermediate milestones:* Borel-conformal / Borel-Euler reached `22/27` `r->t`, `27/27` `t->r`, dominated by direct Koebe conformal summation of $g(U) = (d(U)/c_0)^\gamma$ ($\gamma \le 0$) scaled by the $L_2$ Parseval radius $R_6(g)$ ($K = 6$, order $N_d = 10$, $c = f R_6(g)$ with $f \le 4$).
- **05:15–05:41 (Noise-regularized minimax calibration & Stage 1 freeze)** — Added exact analytic first-order 1%-noise sensitivity $\kappa$ ($\sigma = 0.01$) directly into the minimax objective across $U \in \{4, 6\}$, eliminating near-Taylor overfitting and stabilizing 18/27 subsample draws. Fixed two bugs during prototyping (Nelder–Mead stalling on hard penalty boundaries, and raw-string docstring escape warnings under `-W error`). Froze Stage 1 candidate (`rule_v2.py`, SHA-256 `23f90cdfa116160b8981ebdd64ac89c209828a95641d85e1f70df5cc2687149f`) before opening `fresh.json` or `aniso.json`.
- **05:41–05:47 (First blind test on `fresh.json` and `aniso.json` + diagnosis)** — Evaluated frozen Stage 1 candidate on `fresh.json` and `aniso.json`:
  - Channel `d` passed **48/48 (100%)** across every split (`fresh r->t 12/12`, `fresh t->r 12/12`, `aniso r->t 12/12`, `aniso t->r 12/12`, `99.2%–100.0%` with 1% noise).
  - Channel `q` passed `12/12` on `fresh r->t`, `12/12` on `fresh t->r`, and `12/12` on `aniso t->r`, but dropped to `3/12` on `aniso r->t`. Diagnostic inspection showed that breaking $C_4$ symmetry ($t_y \in [0.7, 0.9]$) on `tilt` drives $c_2(q)/c_0(q)$ positive (up to $+0.096$), shrinking $R_6(q)$ and causing order-6 $\log q$ resummations to overshoot above $c_0$ (`+74%`/`+92%`).
- **05:47–06:19 (Stage 2 channel `q` redesign & exact $U = 8$ check on official sets)** — Kept channel `d` completely unchanged and replaced channel `q` with the canonical imaginary-cut endpoint ($s = -1$, $U = 2 a w/(1 - w^2)$) with algebraic decay prefactor $(1 - w)^\alpha$ ($\alpha \ge 0$) at integer order $N_q = 2$, calibrated with the identical minimax bias-plus-noise objective. Verified exact `transfer.py` results on `dev.json` (`25/27`, `27/27`), `fresh.json` (`12/12`, `12/12`), and `aniso.json` (`11/12`, `12/12`), exact $U = 4$ (`48/48` on `fresh` + `aniso`), 15-subsample stability, and unseen $U = 8$ (`Cluster.exact(8)` on `fresh` + `aniso`: `d` `46/48`, both `12/12`, `6/12`, `6/12`, `12/12`).
- **06:20–06:28 (Literature fetch, final `rule.py` freeze, and launch of 100%-blind 24-per-cluster generation)** — Launched generation of two brand-new 48-instance datasets (`blind_rand24.json`, `seed = 2026`, `ty = 1`; `blind_aniso24.json`, `seed = 2027`, `ty in [0.7, 0.9]`, exact $U = 4, 6, 8$) using the exact `make.py` sampling distribution. Fetched and read primary arXiv TeX sources for `arXiv:2110.05863`, `arXiv:1712.10001`, and `arXiv:2001.09133` (spaced $\ge 15$ s). Cleaned `rule.py` before inspecting any blind instance: removed an unopened literature reference from the docstring, replaced the arbitrary `10.0` initial Parseval upper bound with the exact unconditional bound `min_{g_k != 0} |g_k|^{-1/k}` (52 bisection steps), and guarded `exp(log(val)/gamma)` against float64 overflow under `-W error`; froze `rule.py` (`16557` B, SHA-256 `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909`).
- **08:08–08:19 (100%-blind 24-per-cluster evaluation & clean-room verification)** — Blind dataset generation completed (`blind_rand24.json`: `71012` B, SHA-256 `f98ac58d5aa1115b51f006cc04c2cdb2080a5745c1ec2cee69834b26c33d5817`; `blind_aniso24.json`: `71202` B, SHA-256 `6af3ced34d5a6fdae5f3eef97425149001ab970705f1297f1d02ff6505e21281`). Single-shot evaluation of frozen `rule.py` (`36bc0b4a...`) confirmed equivalence with pre-cleanup `rule_final.py` (`max_rel_diff = 1.05e-15`) and cleared every full-problem and 1%-noise acceptance bar on the first try: `blind_rand24` `24/24` (`99.8%` = `23.96/24` from `2396/2400` 1%-noise draws) `rect -> tilt` and `24/24` (`98.8%` = `23.71/24` from `2371/2400`) `tilt -> rect`; `blind_aniso24` `22/24` (`91.0%` = `21.84/24` from `2184/2400`) `rect -> tilt` and `23/24` (`97.2%` = `23.32/24` from `2332/2400`) `tilt -> rect`. Verified direct drop-in compatibility with untouched upstream `transfer.py` (`dev.json`, `fresh.json`, `aniso.json` with `noise`). Ran clean-room `verify.py` under `env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1` with `-I -B -W error` (77.23 s, 87,044 KB max RSS) and `-I -B -O -W error`: both exited `0` with `0 B` stderr and byte-identical stdout ending in `VERIFIED` (saved as `check_output.txt`); `--extra` exited `2` with `0 B` stdout (normal and `-O`); two tampered-file checks (`dev.json` and `rule.py`) exited `1` with `NOT VERIFIED`; zero 10-gram prose overlaps against all opened arXiv TeX sources and upstream `README.md`.
- **09:30–09:35 (Documentation and proof tightening, code and data byte-identical)** — Kept `rule.py`, `verify.py`, `check_output.txt`, `dev.json`, `fresh.json`, and `aniso.json` unchanged bit-for-bit, and tightened six technical points in `PROOF.md` and `README.md`: removed an erroneous initial algebraic rewrite before the Joukowsky proof of Lemma 1(2); added the exact $O(1)$ equality-boundary expansion $(\cos\theta_b - 1)/(4(1 + \cos\theta_b)) < 0$ in Lemma 1(3) (verified numerically to $O(10^{-8})$ at $c = 10^{-6}$) and quoted the full 6-decimal `branch.txt` values (`3.80` / `2.42`); added the explicit non-degeneracy hypothesis $(c_1, \dots, c_K) \ne 0$ (or all zero) in Lemma 3; refined Table 1 (exact optimal training losses `0.1370, 0.1977, 0.2900, 0.4073` in `0.14–0.41`, canonical endpoint phrasing, and unit Parseval RHS `1`); replaced two rounded-percentage `mean/24` entries with exact raw 100-draw counts (`23.96/24`, `23.32/24`) and adjusted the blind-miss parameter envelope to $t_y \le 0.76, \beta \in [6.69, 7.8]$; and reported the exact quantitative channel-`d` 15-subsample (`18/27`) spread (`27/27` on `dev t->r`, `9–12/12` mean `11.47` on `aniso r->t`, `15–25/27` mean `22.60` / median `25` on `dev r->t`).

## Final package sibling file digests

| file | bytes | SHA-256 |
|---|---:|---|
| `PROOF.md` | 43419 | `54fe65129d73997fae18cfd044713e35514df53e97f50cbd090956736c41fe79` |
| `README.md` | 7607 | `02acc5a1b1abf36fa86d6e69ca4bc913499ca487c458ba653ce047db22c58593` |
| `aniso.json` | 32969 | `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13` |
| `check_output.txt` | 2624 | `c026908240b08b665695de2fa0fab3842d6bc782ee66130f41c59cbac51d29e4` |
| `dev.json` | 73758 | `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620` |
| `fresh.json` | 32959 | `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a` |
| `rule.py` | 16557 | `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909` |
| `verify.py` | 23362 | `e5adf672bd8db194f58fd699fed3bffccca15683d0af0746fee0aa04b370bb52` |
