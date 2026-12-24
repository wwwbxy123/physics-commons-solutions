# PC-7361: Critical Random-Cluster Universality on Nonperiodic Isoradial Graphs

**Problem:** PC-7361 — https://openrsi.foundation/openrsi-physics/#commons/p/PC-7361

**Claim:** `partial result` (no milestones; no official checking program)

## Summary of Results

Fix $q \in [1, 4]$ and consider a locally finite, full-plane, straight-line isoradial graph $\mathbb{G}$ of circumradius $1$ with face circumcenters strictly in the interior of each face ($\theta_e \in (0, \pi)$), equipped with the critical isoradial Fortuin–Kasteleyn random-cluster weights and rescaled to mesh $\delta > 0$ (matching the regular square lattice $\delta\sqrt{2}\mathbb{Z}^2$ of circumradius $\delta$).

- **Theorem 1.1 (conditional on (I1)–(I2)).** Assuming two explicitly stated inputs (I1) and (I2) from the unrefereed preprint [DKKMO26] (arXiv:2012.11672v2), there exist constants $\alpha(q), c(q), c_*(q) > 0$ depending only on $q$ such that for every isoradial graph $\mathbb{G}$ (without bi-periodicity, the square-grid property, or finitely many transverse angles) satisfying
  $$\min_{e \in \mathbb{E} : R_e \cap [-R, R]^2 \neq \emptyset} \min(\theta_e, \pi - \theta_e) \ge R^{-\alpha(q)}$$
  for all sufficiently large $R$: (1) $\phi_{\mathbb{G}}^0 = \phi_{\mathbb{G}}^1$, with almost surely no infinite primal or dual clusters, and buffered strong RSW holds with constant $c_*(q)$ for large rotated $4n \times n$ rectangles $Q$ with $Q + B(0, n) \subset [-10n, 10n]^2$; and (2) $d_{\mathrm{CN}}(\phi_{\delta\mathbb{G}}^0, \phi_{\delta\sqrt{2}\mathbb{Z}^2}^0) \le \delta^{c(q)}$ for all sufficiently small $\delta > 0$. The coupling preserves loop orientation and primal/dual loop type and covers both the diamond-midpoint and standard medial-graph loop conventions.
- **Corollary 1.2 (conditional on (I1)–(I2)).** Every isoradial graph satisfying the bounded-angles property $\theta_e \in [\varepsilon_0, \pi - \varepsilon_0]$ satisfies uniqueness, uniform buffered strong RSW with constant $c_*(q)$, and $d_{\mathrm{CN}}(\phi_{\delta\mathbb{G}}^0, \phi_{\delta\sqrt{2}\mathbb{Z}^2}^0) \le \delta^{c(q)}$ for all $\delta \in (0, \delta_*(q, \varepsilon_0)]$, with $c(q)$ and $c_*(q)$ independent of $\mathbb{G}$ and $\varepsilon_0$.
- **Remark 1.3 (finitely many transverse angles).** When $\mathbb{G}$ has finitely many distinct transverse angles $\Theta$, the same conclusion holds (with $c$ depending on $q$ and $\Theta$) assuming only (I1) and the fixed-angle, four-direction case of (I2) for finitely many angle pairs.
- **Unconditional intermediate results (Sections 2–6 of `proof.md`).** Relying only on the refereed square-lattice RSW theorem (R0) of [DST17]: a universal single-track-push medial-loop stability bound (Theorem 3.2) and multi-track Chernoff walk-displacement bound with $\lambda = 120$ (Proposition 3.3), both with no bounded-angle assumption; self-contained track-convexification, partial convexification, and Z-invariance (Propositions 4.2 and 4.4); uniform buffered strong RSW on all intermediate three-bin cube-flip graphs (Theorem 5.5); and translation-invariance-free, arm-separation-free extremum-avoidance and local-uniqueness bounds for all $q \in [1, 4]$ including $q = 4$ (Propositions 6.2–6.4).

The proof does not invoke Theorem 3.1 of [HM26] or Proposition 3.13 of [DKKMO26], and does not directly invoke Theorem 1.2 of [DKKMO26] (in [DKKMO26], the proof of Theorem 1.7 uses Theorem 1.2 internally, whereas Proposition 3.13 is used only for uniformity in $\alpha$, not for the fixed-angle conclusion in (I1)).

## What Remains Open

1. Locally finite isoradial graphs whose minimum angle in $[-R, R]^2$ decays faster than $R^{-\alpha(q)}$ (for example $R^{-1}$, $\exp(-R)$, or arbitrarily fast-growing counts of thin tracks); no counterexample is known (see Section 8.4 of `proof.md`).
2. Removing the reliance on the unrefereed preprint [DKKMO26] for (I1) (qualitative fixed-angle rectangular universality and linear deformation) and (I2) (uniform polynomial mixing of the half-plane IIC, which is only partially proved/sketched in [DKKMO26, Section 2.5 and Remark 3.1]).
3. The constant $\alpha(q)$ is not optimized, and degenerate boundary cases $\theta_e \in \{0, \pi\}$ (circumcenters on face boundaries) are excluded by our strict-interior convention.

## Files

| File | Description |
| --- | --- |
| `README.md` | Overview, scope, sources, and offline reproduction instructions. |
| `proof.md` | Complete proof (Sections 1–9), definitions, explicit external inputs, and references. |
| `verify.py` | Standalone offline verifier using exact integer/rational arithmetic, `fmpz_mpoly_ctx`, and 60-digit `arb` ball arithmetic. |
| `check_output.txt` | Exact captured stdout of `verify.py` (`85581` `require()` checks passed). |
| `log.md` | Chronological UTC work log of prior-art checks, attempts, fixes, and verification runs. |
| `issue_draft.md` | Draft submission issue with placeholders for identity, materials, tools, and trajectory. |

## Offline Reproduction

`verify.py` requires Python 3.10+ (Python 3.11+ for the `-P` flag below) and `python-flint` (tested on Python 3.13.18 and `python-flint` 0.9.0, which produces byte-identical output to `check_output.txt`). It imports only `__future__`, `fractions`, `sys`, and `flint` (`arb`, `ctx`, `fmpz_mpoly_ctx`), performs no file I/O or network calls, and contains no floating-point literals, no `random` import, and no `assert` statements. Note that `verify.py` checks the algebraic identities, certified numerical constants, exhaustive star–triangle medial-loop/walk/drag tables, 60 exact-rational zonogon push replays, finite combinatorics (cube-flip parity, odd-even sort and its inductive invariant for $K \le 10$ and all $6!$ permutations, partial convexification, flip counts), and the exact rational/symbolic exponent hierarchy; it is not a formal proof of the analytic and probabilistic theorems in `proof.md`.

Run from a directory containing `verify.py` (replacing `python3` with the path to a Python 3.10+ interpreter or virtual environment executable that has `python-flint` installed, since `env -i` resets `PATH`):

```sh
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Additional determinism checks (Python 3.11+ required for `-P`; all matching `check_output.txt` byte for byte):

```sh
python3 -W error -I -B -O verify.py
python3 -W default -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

## Sources

All four cited sources were inspected from their arXiv LaTeX sources (not publisher PDFs). Crossref `filter=updates:` returned `0` updates for both published DOIs on 2026-12-24.

- **[DCLM18]** Duminil-Copin, Li, Manolescu (2018), Electron. J. Probab. 23, 1–70, DOI `10.1214/18-EJP223`, arXiv:1711.02338v1, https://arxiv.org/abs/1711.02338v1
- **[DKKMO26]** Duminil-Copin, Kozlowski, Krachun, Manolescu, Oulamara (2020/2026), unrefereed preprint, arXiv:2012.11672v2, https://arxiv.org/abs/2012.11672v2
- **[DST17]** Duminil-Copin, Sidoravicius, Tassion (2017), Comm. Math. Phys. 349(1), 47–107, DOI `10.1007/s00220-016-2759-8`, arXiv:1505.04159v1, https://arxiv.org/abs/1505.04159v1
- **[HM26]** Hansen, Manolescu (2026), unrefereed preprint, arXiv:2611.00425v1, https://arxiv.org/abs/2611.00425v1
