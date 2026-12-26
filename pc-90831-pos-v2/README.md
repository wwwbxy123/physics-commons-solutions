# PC-90831 — Unified Hyperbolic Conformal-Map Resummation Rule (Revision 1)

## Result

This package provides the revised positive solution to Physics Commons problem **PC-90831** (`OpenRSI-Foundation/physics-commons` proposal issue #6839, submission issue #7395, revision 1): a single deterministic procedure `train(instances) -> rule` (`rule.py`, 531 lines, 21,565 bytes, SHA-256 `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`, conforming to the upstream `transfer.py` interface). It maps exact order-10 fixed-density interaction series to the uniform d-wave (`d`) and $(0, \pi)$ (`q`) pair susceptibilities at $U = 6t$ across both eight-site Hubbard clusters (`rect` and `tilt`) over $t' \in [-0.3, -0.1]$, $\beta \in [4, 8]$, $n \in [0.80, 0.95]$, and $t_y = 1$ or $t_y \in [0.7, 0.9]$, calibrating all continuous parameters solely from the 27 instances (`coeff` and `exact` at $U \in \{4, 6\}$) of the other cluster in `dev.json`.

- **Official datasets (untouched `transfer.py` at $U = 6t$, 20% tolerance, 100-draw 1% noise; `102/102` clean, also `102/102` at $U = 4t$):**
  - `dev.json`: `rect -> tilt` **27/27** (`d 27, q 27`, worst `0.1742`, 1% noise `2675/2700` = `99.07%`, printed `99%`); `tilt -> rect` **27/27** (`d 27, q 27`, worst `0.0876`, 1% noise `2685/2700` = `99.44%`, printed `99%`).
  - `fresh.json`: `rect -> tilt` **12/12** (`d 12, q 12`, worst `0.1436`, 1% noise `1196/1200` = `99.67%`, printed `100%`); `tilt -> rect` **12/12** (`d 12, q 12`, worst `0.0668`, 1% noise `1200/1200` = `100.00%`, printed `100%`).
  - `aniso.json`: `rect -> tilt` **12/12** (`d 12, q 12`, worst `0.1390`, 1% noise `1193/1200` = `99.42%`, printed `99%`); `tilt -> rect` **12/12** (`d 12, q 12`, worst `0.0389`, 1% noise `1200/1200` = `100.00%`, printed `100%`).
- **Single-shot post-freeze 24-per-cluster `make.py` evaluations (`rule.py` frozen at `2026-12-25T23:32:49Z` before opening any held-out or blind file; exact unrounded `hits/2400` shown alongside `score.py`'s integer-rounded `4.0%`, fixed `seed = 6`, one 11-element factor vector per channel shared across instances per draw):**
  - *Retrospective prior-submission held-out sets* (from issue #7395; not newly generated for this revision, unopened here until after the freeze; `188/192` clean, `18756/19200` noisy):
    - `blind_rand24.json` (seed `2026`, iso, bar `22/24`): `rect -> tilt` **24/24** (worst `0.1567`, noise `2400/2400` = `24.00/24`, `100%`); `tilt -> rect` **24/24** (worst `0.0765`, noise `2400/2400` = `24.00/24`, `100%`).
    - `ref_rand24.json` (seed `31415`, iso, bar `22/24`): `rect -> tilt` **24/24** (worst `0.1498`, noise `2399/2400` = `23.99/24`, `100%`); `tilt -> rect` **24/24** (worst `0.0692`, noise `2400/2400` = `24.00/24`, `100%`).
    - `blind_aniso24.json` (seed `2027`, aniso, bar `20/24`): `rect -> tilt` **22/24** (`d 22, q 24`, worst `0.2702`, noise `2226/2400` = `22.26/24`, `93%`); `tilt -> rect` **24/24** (worst `0.0619`, noise `2400/2400` = `24.00/24`, `100%`).
    - `ref_aniso24.json` (seed `27182`, aniso, bar `20/24`): `rect -> tilt` **22/24** (`d 22, q 24`, worst `0.3379`, noise `2131/2400` = `21.31/24`, `89%`); `tilt -> rect` **24/24** (worst `0.0475`, noise `2400/2400` = `24.00/24`, `100%`).
  - *Reviewer's revision-1 seed* (comment `8071734976`; completed at `2026-12-25T23:51:01Z` and evaluated after the freeze; prior commit `3e19fc8` reproduced `19/24`, `86%` `rect -> tilt` and `24/24`, `99%` `tilt -> rect`):
    - `rand_81223150.json` (seed `81223150`, iso, bar `22/24`): `rect -> tilt` **24/24** (worst `0.1365`, $\beta > 7$: `9/9`, noise `2399/2400` = `23.99/24`, `100%`; $U = 4$: `23/24`, worst `0.2045`); `tilt -> rect` **24/24** (worst `0.0669`, noise `2400/2400` = `24.00/24`, `100%`).
  - *Newly generated post-freeze blind sets* (started and completed strictly after the freeze; `95/96` clean, `9513/9600` noisy):
    - `rand_104729.json` (seed `104729`, iso, bar `22/24`): `rect -> tilt` **24/24** (worst `0.1670`, $\beta > 7$: `8/8`, noise `2388/2400` = `23.88/24`, `100%`); `tilt -> rect` **24/24** (worst `0.0744`, noise `2397/2400` = `23.97/24`, `100%`).
    - `aniso_104730.json` (seed `104730`, aniso, bar `20/24`): `rect -> tilt` **23/24** (`d 23, q 24`, worst `0.2205`, $\beta > 7$: `3/3`, noise `2328/2400` = `23.28/24`, `97%`); `tilt -> rect` **24/24** (worst `0.0444`, noise `2400/2400` = `24.00/24`, `100%`).
  - *Combined across all seven sets:* **331/336** (`98.51%`) clean (`d 331/336`, `q 336/336`; `14/14` clean bars and `14/14` 1%-noise bars cleared on the first draw; `33068/33600 = 98.42%` noisy, zero `NaN`s; `335/336` at $U = 4t$).
- **Scope and limitations:** We claim the **full problem** at $U = 6t$ (20% relative tolerance on both `d` and `q`) and the **1% multiplicative Gaussian coefficient noise further result** (100 draws, `score.py` protocol; note `score.py`'s `4.0%` rounding can mask `22/24 = 91.67%` or `20/24 = 83.33%`, so exact `hits/2400` are reported). The pass claims are empirical on the tested datasets (Lemmas 1–6 prove exact map, scale, recurrence, Taylor-matching, and equivariance properties, not a worst-case 20% error bound or infinite-order convergence; final acceptance rests on fresh reviewer seeds). Neither the 3% tolerance goal nor the $U = 8t$ further result is claimed (at $U = 8t$, `tilt -> rect` is `72/72` and `q` is `46/48` official plus `92/96` on retrospective held-out seeds `2026`/`2027`, while `d` on `rect -> tilt` overshoots positively; for $p_0 > 0$ and $\rho_2(u) > 0$, $\hat{d}(U)$ is not monotone and does not decay to $0$ or as $U^{-3/2}$ as $U \to +\infty$, instead satisfying $\hat{d}(c; U_n) \to c_0$ along $V(U_n) \ge 0$; see `PROOF.md` Lemma 5(3) and Sections 5.4 and 7).

## Method

Both channels share the hyperbolic conformal map $\psi_c(w) = c w / \sqrt{1 - w^2}$ (inverse $w(U) = U / \sqrt{U^2 + c^2}$), which maps the open unit disk biholomorphically onto $\Omega_c = \{U = x + i y \in \mathbb{C} : y^2 - x^2 < c^2 / 2\}$ (containing $\mathbb{R}$, with $\operatorname{dist}(0, \partial\Omega_c) = c / \sqrt{2}$). Each channel is strictly univariate, homogeneous of degree 1 in amplitude, and equivariant under coupling-scale rescaling $U \mapsto \lambda U$ (Lemma 6 in `PROOF.md`). Each channel fits two dimensionless parameters in $[0, 10] \times [0.05, \sqrt{2}]$ by minimizing the unweighted sum of root-mean-square log errors at $U = 6$ and $U = 4$ on the single training cluster (no noise-penalty weight):

1. **Channel `d` (`POWER_D = 2`, `LOW_SCALE_ORDER_D = 2`, `ASYMP_DEG_D = 3`, `ORDER_D = 9`, `SCALE_ORDER = 10`):** Forms $u = ((c_0 / d)^2 - 1) / 2$, computes its $L_2$ Parseval radius $R_{10}(u)$ and inverse order-2 Parseval radius $\rho_2(u) = 1 / R_2(u)$ ($0$ if $u_1 = u_2 = 0$), sets $p = p_0 U \rho_2(u)$, expands $g_p = (\exp(p u) - 1) / p$ via a division-free recurrence, sets $c_{\mathrm{map}} = f_d R_{10}(u)$, factors out $(1 + (U / c_{\mathrm{map}})^2)^{3/2} = (1 - w^2)^{-3/2}$, sums through $w^9$ to obtain $V$, and inverts $\hat{u} = \log(1 + p V) / p$, $\hat{d} = c_0 / \sqrt{1 + 2 \hat{u}}$. Matches $d(U)$ through $O(U^9)$.
2. **Channel `q` (`POWER_Q = 1`, `ORDER_Q = 10`, `SCALE_ORDER = 10`):** Forms $a = q / c_0$ and $b = 1 / a$, sets $c_{\mathrm{map}} = f_q R_{10}(a)$, expands $h(w) = (1 - w)^{\alpha_q} b(\psi_{c_{\mathrm{map}}}(w)) \bmod w^{11}$, and returns $\hat{q} = c_0 (1 - w)^{\alpha_q} / \sum_{m=0}^{10} h_m w^m$. Matches $q(U)$ through $O(U^{10})$.

All seven model integer orders and degrees are at most 10 and were selected using the three official datasets (`dev.json`, `fresh.json`, `aniso.json`) only; all 26 distinct numeric AST literals (170 occurrences) in `rule.py` — including the three `int > 10` literals (`53`, `64`, `500`) and non-binding float precision/optimizer controls — are audited against Conditions 1–3 in `PROOF.md` Section 4.

## Files

- `rule.py` — standalone implementation of `train(instances) -> rule` (531 lines, 21,565 bytes, SHA-256 `a0eb8507ee291f61c105c246a764b0bcd75c34b7a5d77125e75fc841777864cf`), compatible directly with upstream `transfer.py`.
- `PROOF.md` — full specification, prior-art comparison table, Lemmas 1–6 with self-contained proofs, Condition 1–3 audit (including all 26 AST numeric literals), official and blind results, ablations, references, and limitations.
- `verify.py` — standalone verifier (Python 3 stdlib + `numpy` + `scipy`). Checks file digests and `rule.py` AST/literals, Lemmas 1–6 (exact `Fraction`, 60-digit `Decimal`, and numerical hygiene), calibration/interiority/refinement/widened-box multi-start optimality/$c_1 = 0$ continuity/15-subsample stability, official benchmarks (100% direct `rule()` calls for clean and 100-draw 1% noise, plus $U = 4$ and $U = 8$), and all seven bundled held-out and blind datasets (`make.py` RNG parameter parity, 100% direct `rule()` clean evaluation, and 100-draw 1% noise via the vectorized batch path verified against direct `rule()` on all 20,400 official noisy evaluations plus the first 5 draws, every non-finite draw, and every draw with $\lvert \mathrm{err} - 0.2 \rvert < 0.01$). Exits `0` ending with `VERIFIED`, `1` ending with `NOT VERIFIED`, and `2` (empty stdout) on unexpected arguments.
- `check_output.txt` — verbatim stdout of `verify.py` on the final files.
- `transfer_output.txt` — verbatim stdout of untouched upstream `transfer.py ... noise` (calling `rule()` directly on every draw) on the three official datasets and all seven bundled held-out and blind datasets, plus the commit `3e19fc8` reproduction on `rand_81223150.json`.
- `dev.json`, `fresh.json`, `aniso.json` — unmodified copies of the three pinned upstream datasets (CC BY 4.0, attributed below).
- `u8_fresh_aniso.json` — exact $U = 8$ values (`Cluster.exact(8)`) for the 48 instances of `fresh.json` and `aniso.json`.
- `blind_rand24.json` (seed `2026`), `blind_aniso24.json` (seed `2027`), `ref_rand24.json` (seed `31415`), `ref_aniso24.json` (seed `27182`) — four retrospective prior-submission held-out 48-instance (24 per cluster) `make.py` datasets from issue #7395 (not newly generated for this revision; unopened in this revision until after the `23:32:49Z` freeze; seeds `2026` and `2027` also include exact $U = 8$ from `Cluster.exact(8)`).
- `rand_81223150.json` (seed `81223150`) — the reviewer's revision-1 48-instance `make.py` dataset (completed and evaluated after the freeze).
- `rand_104729.json` (seed `104729`), `aniso_104730.json` (seed `104730`) — two newly generated post-freeze blind 48-instance `make.py` datasets.
- `log.md` — dated UTC work log including the pre-freeze record, exploration summary, all blind evaluations, and byte sizes and SHA-256 digests of consulted sources and package files.
- `issue_draft.md` — draft updated solution issue text for issue #7395.
- `LICENSE-APACHE-2.0.txt`, `LICENSE-CC-BY-4.0.txt` — license texts (code under Apache-2.0; text and data under CC BY 4.0).

## How to run

Requires Python 3 (tested with Python 3.13.18), `numpy` (tested with 2.5.5), and `scipy` (tested with 1.18.1). From this directory:

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -I -B -W error verify.py
```

(Substitute the path to the Python interpreter with `numpy` and `scipy` installed if it resides in a virtual environment.) Expected runtime is about 6.5 minutes of CPU time (measured `384.74 s` user, `7.25 s` sys, `704.76 s` wall under shared load, `119,476 KB` max RSS for `-I -B -W error`) on one CPU core, with empty stderr and final stdout line `VERIFIED`.

To run directly with the pinned upstream `transfer.py` (with 1% noise test):

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B path/to/upstream/transfer.py dev.json fresh.json rule.py noise
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B path/to/upstream/transfer.py dev.json aniso.json rule.py noise
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -B path/to/upstream/transfer.py dev.json rand_81223150.json rule.py noise
```

## Sources and attribution

- Problem statement: Jiewen Wang (`wjw12`), Physics Commons PC-90831, `https://github.com/OpenRSI-Foundation/physics-commons/issues/6839` (CC BY 4.0).
- Problem materials: Jiewen Wang (`wjw12`), `https://github.com/wjw12/openrsi-series-resummation/tree/fba8c37811a07e0bbe3f1b5dad46887f76405451`. The upstream repository contains no separate license file; in the confirmation section of issue #6839, the proposer granted OpenRSI Foundation permission to archive and redistribute the pinned materials with text and data under CC BY 4.0 and code under Apache-2.0. The unmodified data files `dev.json` (`73,758` B, SHA-256 `575152ea2ebc6d0ec0fcf93237a330c6c829f888836fab2b4febce80c7154620`), `fresh.json` (`32,959` B, SHA-256 `0578c162d0b7b38e0cd179400c45b56361db6a3a6c6312aed9c4449d11128c8a`), and `aniso.json` (`32,969` B, SHA-256 `58937adc2082bcd3139fb41c1bb8cf90f583272cd83d4d17abd3a21d91627c13`) are bundled here (attributed to Jiewen Wang / `wjw12`, CC BY 4.0), together with the seven `make.py`-generated held-out and blind datasets and `u8_fresh_aniso.json`. No upstream code is copied or bundled; `rule.py` and `verify.py` were written from scratch.
- Accepted-contributions index: `https://openrsi.foundation/openrsi-physics/data/commons_contributions.json` (checked 2026-12-25; lists accepted Grade B partial-item-3 negative results #7193 and #7206).
- Opened peer-reviewed literature (arXiv `/abs/` and PDFs, plus Crossref `filter=updates:` = 0; digests in `log.md`):
  - Fedor Šimkovic IV and Evgeny Kozik, *Physical Review B* **100**, 121102 (2019), `https://doi.org/10.1103/PhysRevB.100.121102`, `arXiv:1712.10001v4`.
  - Riccardo Rossi, Fedor Šimkovic IV, and Michel Ferrero, *EPL (Europhysics Letters)* **132**, 11001 (2020), `https://doi.org/10.1209/0295-5075/132/11001`, `arXiv:2001.09133v1`.
  - Fedor Šimkovic IV, Riccardo Rossi, and Michel Ferrero, *Physical Review Research* **4**, 043201 (2022), `https://doi.org/10.1103/PhysRevResearch.4.043201`, `arXiv:2110.05863v1`.
- Software: Python 3.13.18, NumPy 2.5.5, SciPy 1.18.1.
