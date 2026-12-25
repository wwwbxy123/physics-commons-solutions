# PC-90831 — Transferable Conformal-Map Resummation Rule for Eight-Site Hubbard Pair Responses

## Result

This package provides a positive solution to Physics Commons problem **PC-90831** (`OpenRSI-Foundation/physics-commons` issue #6839): a single rule `train(instances) -> rule` (`rule.py`, conforming to the `transfer.py` interface) that maps order-10 exact fixed-density interaction series to the uniform d-wave (`d`) and $(0, \pi)$ (`q`) pair responses at $U = 6t$ across both eight-site Hubbard clusters (`rect` and `tilt`), calibrating all continuous parameters solely from the other cluster of `dev.json`.

- **Official datasets (`transfer.py` at $U = 6t$, 20% tolerance, 100-draw 1% noise):**
  - `dev.json`: `rect -> tilt` **25/27** (`d 25, q 25`, 1% noise **87%**); `tilt -> rect` **27/27** (`d 27, q 27`, 1% noise **99%**).
  - `fresh.json`: `rect -> tilt` **12/12** (`d 12, q 12`, 1% noise **100%**); `tilt -> rect` **12/12** (`d 12, q 12`, 1% noise **100%**).
  - `aniso.json`: `rect -> tilt` **11/12** (`d 12, q 11`, 1% noise **92%**); `tilt -> rect` **12/12** (`d 12, q 12`, 1% noise **100%**).
- **100%-blind 24-per-cluster test sets (`make.py` `seed = 2026` random and `seed = 2027` anisotropic, generated *after* freezing `rule.py`):**
  - `random` (`seed = 2026`, $t_y = 1$, bar $\ge 22/24$): `rect -> tilt` **24/24** (`d 24, q 24`, worst `17.1%`, 1% noise **99.8%** = `23.96/24`); `tilt -> rect` **24/24** (`d 24, q 24`, worst `14.1%`, 1% noise **98.8%** = `23.71/24`).
  - `anisotropic` (`seed = 2027`, $t_y \in [0.7, 0.9]$, bar $\ge 20/24$): `rect -> tilt` **22/24** (`d 22, q 23`, worst `34.6%`, 1% noise **91.0%** = `21.84/24`); `tilt -> rect` **23/24** (`d 23, q 24`, worst `23.2%`, 1% noise **97.2%** = `23.32/24`).
- **Scope and limitations:** Claims the **full problem** at $U = 6t$ (20% tolerance) and the **1% noise** further result. At unseen $U = 8t$, channel `d` retains high accuracy (`46/48` on `fresh` + `aniso`, `87/96` on the blind 24-instance draws), whereas channel `q` drops below threshold on two directions (`6/12` `fresh tilt -> rect`, `7/12` `aniso rect -> tilt`), so full $U = 8t$ transfer is not claimed. The 3% tolerance stretch goal is not achieved (median errors are 6%–14% at $U = 6t$).

## Method

Both channels use canonical pure-integer endpoints of the slit-plane conformal family $U = c w / [(1 - w)(1 - s w)]$ ($s \in \{+1, -1\}$) summed as pole-free polynomials in $w$, calibrated deterministically on the single training cluster's exact $U = 4$ and $U = 6$ values by minimizing worst-case combined log-bias and exact analytic first-order 1%-noise sensitivity ($\sigma = 0.01$):

1. **Channel `d` ($s = +1$, Koebe slit-plane map, $K = 6$, order $N_d = 10$):** Power-transforms $g(U) = (d(U)/c_0)^\gamma$ ($\gamma \le 0$, or $\log(d(U)/c_0)$ at $\gamma = 0$), computes the $L_2$ Parseval radius $R_6(g)$ solving $\sum_{k=1}^6 g_k^2 R_6^{2k} = 1$, maps $U = c w/(1 - w)^2$ with $c = f R_6(g)$ ($f \le 4$) via the exact binomial matrix $M^{(+1)}_{k,j} = \binom{k+j-1}{2j-1}$, sums through $w^{10}$, and inverts the power. This construction is strictly equivariant under simultaneous amplitude and coupling-unit rescalings $d \mapsto \alpha d$, $U \mapsto \lambda U$ (Lemma 3 in `PROOF.md`).
2. **Channel `q` ($s = -1$, imaginary-cut map, order $N_q = 2$):** Applies the algebraic strong-coupling decay prefactor $(1 - w)^\alpha$ ($\alpha \ge 0$) in $U = 2 a w / (1 - w^2)$ ($w(U) = U / (a + \sqrt{a^2 + U^2})$), yielding a strictly positive three-term linear formula $\hat{q}(U) = W_0 c_0 + W_1 c_1 + W_2 c_2$ matching $q(U)$ through $O(U^2)$ while damping $C_4$-breaking $c_2(q) > 0$ overshoots on anisotropic `tilt` (Lemma 4 in `PROOF.md`).

All integer orders (`6`, `10`, `2`) are at most 10; all non-learned constants are derived without $U > 0$ values; one smooth formula serves both clusters without any $c_1 = 0$ branching or model inversion (Section 4 of `PROOF.md`).

## Files

- `rule.py` — standalone implementation of `train(instances) -> rule` (`16,557` bytes, SHA-256 `36bc0b4ad238db786287ef34cd29a9b2b2f7cc409f87c4a103175bbdd3f18909`), compatible directly with upstream `transfer.py`.
- `PROOF.md` — full mathematical specification, Lemmas 1–5, Condition 1–3 compliance audit, official and blind 24-instance results, relation to earlier work, and limitations.
- `verify.py` — standalone verifier (Python 3 stdlib + `numpy` + `scipy`). Verifies file digests and `rule.py` AST/imports, checks all algebraic/analytic/equivariance/finite-difference identities, verifies strict interiority, refinement stability, $c_1 = 0$ continuity, and subsample stability, and reproduces all official transfer benchmarks (`dev.json`, `fresh.json`, `aniso.json`, clean + 1% noise + $U = 4$). Exits `0` ending with `VERIFIED` on success, `1` with `NOT VERIFIED` on failure, and `2` on unexpected arguments.
- `dev.json`, `fresh.json`, `aniso.json` — unmodified copies of the three pinned upstream datasets (CC BY 4.0, attributed below).
- `check_output.txt` — verbatim stdout of `verify.py` on the final files.
- `log.md` — dated UTC work log including failed explorations, Stage 1 to Stage 2 development record, and byte sizes and SHA-256 digests of all consulted sources.

## How to run

Requires Python 3 (tested with Python 3.13.18), `numpy` (tested with 2.5.5), and `scipy` (tested with 1.18.1). From this directory:

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

(Substitute the path to the Python interpreter that has `numpy` and `scipy` installed if it is inside a virtual environment.) Expected runtime is roughly 77 s on one CPU core (`< 100 MB` RAM), with empty stderr and final stdout line `VERIFIED`.

To run directly with the pinned upstream `transfer.py` (with 1% noise test):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 transfer.py dev.json fresh.json rule.py noise
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 transfer.py dev.json aniso.json rule.py noise
```

## Sources and attribution

- Problem statement: Jiewen Wang (`wjw12`), Physics Commons PC-90831, `https://github.com/OpenRSI-Foundation/physics-commons/issues/6839` (CC BY 4.0).
- Problem materials: Jiewen Wang (`wjw12`), `https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451`. The upstream repository contains no separate license file; in the confirmation section of issue #6839, the proposer granted OpenRSI Foundation permission to archive and redistribute the pinned materials with text and data under CC BY 4.0 and code under Apache-2.0. Only the unmodified data files `dev.json` (`73,758` B, SHA-256 `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620`), `fresh.json` (`32,959` B, SHA-256 `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a`), and `aniso.json` (`32,969` B, SHA-256 `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13`) are bundled here (attributed to Jiewen Wang / `wjw12`, CC BY 4.0). No upstream code is copied or bundled; `rule.py` and `verify.py` were written from scratch.
- Consulted peer-reviewed literature (opened directly from arXiv sources; digests in `log.md`): F. Šimkovic IV and E. Kozik, Phys. Rev. B 100, 121102 (2019), `arXiv:1712.10001`; R. Rossi, F. Šimkovic IV, and M. Ferrero, EPL 132, 11001 (2020), `arXiv:2001.09133`; F. Šimkovic IV, R. Rossi, and M. Ferrero, Phys. Rev. Research 4, 043201 (2022), `arXiv:2110.05863`.
- Software: Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1.
