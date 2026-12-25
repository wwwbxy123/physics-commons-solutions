# PC-16068: Capillary Suppression of the Benjamin–Feir Instability for Generalized Solitary Water Waves

- **Problem:** PC-16068 (`PC-016068`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-16068
- **Claim:** `full solution` (two-dimensional linear spectral question, in the full 2D incompressible, irrotational capillary–gravity Euler equations over a flat bed; no official checking program exists for this problem)
- **Answer:** **Yes**, with a certified, strictly increasing, real-analytic threshold curve $\mathrm{Bo}_* : [1, \mathrm{Fr}_*] \to (0, 1/3]$.

## Summary of Results

1. **Certified threshold curve (Theorem 1.1).** For every $(\mathrm{Bo}, \mathrm{Fr}) \in (0, 1/3) \times [1, \infty)$, the resonant ripple wavenumber $\kappa = \kappa(\mathrm{Bo}, \mathrm{Fr}) > 0$ solving $(1 + \mathrm{Bo}\,\kappa^2)\tanh(\kappa)/\kappa = \mathrm{Fr}^2$ is unique and avoids all Wilton resonances ($n \ge 2$), the group-velocity/long-wave resonance ($D_{H,T} < 0$), $\breve{c}_{H,T} = 0$ ($\breve{c}_{H,T} < 0$), and zero dispersion ($e_{22} < 0$). There is a unique, strictly increasing, real-analytic curve $\mathrm{Bo}_* : [1, \mathrm{Fr}_*] \to (0, 1/3]$ (with $\mathrm{Bo}_*(\mathrm{Fr}_*) = 1/3$) such that $(T, H) = (\mathrm{Bo}\,\kappa^2, \kappa)$ lies in the Hsiao–Maspero BF-stable region $\mathcal{S}$ iff $1 \le \mathrm{Fr} < \mathrm{Fr}_*$ and $\mathrm{Bo}_*(\mathrm{Fr}) < \mathrm{Bo} < 1/3$, satisfies $e_{\mathrm{WB}} = 0$ iff $1 \le \mathrm{Fr} < \mathrm{Fr}_*$ and $\mathrm{Bo} = \mathrm{Bo}_*(\mathrm{Fr})$, and lies in the BF-unstable region $\mathcal{U}$ otherwise (in particular for all $\mathrm{Fr} \ge \mathrm{Fr}_*$ and $0 < \mathrm{Bo} < 1/3$).
2. **Self-contained GSW existence and exact Stokes-tail matching (Theorem 1.2).** For any compact $[B_-, B_+] \subset (0, 1/3)$, any convention among (C1) conformal/flux–Bernoulli, (C2) Stokes' first / Bernoulli-reference, (C3) Stokes' second / mean-depth zero-mass-flux, or $(h_{\mathrm{mean}}, c_{\mathrm{phys}})$, every $\mathrm{Fr} > 1$ with $\varepsilon_* = \sqrt{1 - \mathrm{Fr}^{-2}} \in (0, \varepsilon_0]$, and every $a_c \in [0, (\varepsilon_*/2)^{9/2}]$, we construct a classical, steady, even GSW of the full 2D Euler equations with exact parameters $(\mathrm{Bo}, \mathrm{Fr})$, crest $\eta_{\mathrm{phys}}(0)/h = \varepsilon_*^2 + O(\varepsilon_*^{7/2})$, and tail amplitude $a = \sqrt{a_c^2 + a_s^2} \in [a_c, 4\varepsilon_*^{9/2}]$ (strictly nonzero for $a_c > 0$; $|a_s| \le M_2 \varepsilon_*^5$), converging exponentially in $C^6$ to phase-shifted copies of an exact small-amplitude Stokes wave in the Hsiao–Maspero normalization (sharing the exact same conformal depth $d = H + f_{\mathfrak{s}}$).
3. **Global tail spectrum and essential-spectrum invariance (Theorem 1.3).** Combining compact-subset uniformity of the Hsiao–Maspero near-origin reduction (including across $\mathrm{Fr} = 1$), a uniform $|\lambda| \le C_3$ bound, and Krein-definiteness away from the origin (via a certified proof of $\mathrm{Bo}_2'(q) < 0$ and strict concavity of $\sigma_-$), we obtain the full $L^2(\mathbb{R})$ spectrum of the small periodic tail. A three-piece conformal parametrix and phase-shrinking homotopy (needed because the linearized operator is quasilinear, nonlocal, and phase-shifted at $\pm\infty$) yields $\sigma_{\mathrm{ess}, k}(\mathcal{L}_{\mathrm{ZCS}}) = \sigma_{L^2(\mathbb{R})}(\mathcal{L}_{\mathrm{tail}})$ for $k = 1, 2, 3, 4$ (and $k = 5$ whenever $\sigma(\mathcal{L}_{\mathrm{tail}}) \subset i\mathbb{R}$) on $X = L^2(\mathbb{R}, \mathbb{C})^2$ with domain $Y = H^2(\mathbb{R}, \mathbb{C}) \times H^1(\mathbb{R}, \mathbb{C})$, plus exponential decay of every $W^{2,\infty} \times W^{1,\infty}$ eigenmode at $\lambda \notin \sigma(\mathcal{L}_{\mathrm{tail}})$.
4. **Suppression of the BF instability (Theorem 1.4) and conditional extension (Corollary 1.5).** For any compact $I_{\mathrm{u}} \subset (0, \mathrm{Bo}_*(1))$ and $I_{\mathrm{s}} \subset (\mathrm{Bo}_*(1), 1/3)$, there exists $\delta > 0$ such that at every fixed $\mathrm{Fr} \in (1, 1 + \delta]$: for $\mathrm{Bo} \in I_{\mathrm{u}}$ and $a_c \in (0, (\varepsilon_*/2)^{9/2}]$ (or $a_c = 0$ when $a_s \neq 0$), $\sigma_{\mathrm{ess}, k}(\mathcal{L}_{\mathrm{ZCS}}) \setminus i\mathbb{R}$ ($k = 1, 2, 3, 4$) is the full non-imaginary BF figure-eight $\Gamma_{\mathrm{BF}}$; for $\mathrm{Bo} \in I_{\mathrm{s}}$ and all $a_c \in [0, (\varepsilon_*/2)^{9/2}]$, $\sigma_{\mathrm{ess}, k}(\mathcal{L}_{\mathrm{ZCS}}) \subset i\mathbb{R}$ for all $k = 1, 2, 3, 4, 5$, any $\lambda \in \sigma(\mathcal{L}_{\mathrm{ZCS}}) \setminus i\mathbb{R}$ is an isolated finite-multiplicity eigenvalue in $\{|\lambda| \le C_3\}$, and every $W^{2,\infty} \times W^{1,\infty}$ eigenmode with $\operatorname{Re}\lambda \neq 0$ decays exponentially. Corollary 1.5 states the conditional analogue at arbitrary $\mathrm{Fr} > 1$ assuming existence of a sufficiently small-tail steady GSW away from $\mathrm{Bo} = \mathrm{Bo}_*(\mathrm{Fr})$.

## Key Certified Enclosures (from `check_output.txt`)

| Quantity | Certified strict enclosure |
|---|---|
| $\kappa_1 = \kappa_*(1)$ | (8.22064687846372783647, 8.22064687846372783648) |
| $\mathrm{Bo}_*(1)$ | (0.10684745731879295093, 0.10684745731879295094) |
| $T_*(1)$ | (7.22064806853471167440, 7.22064806853471167441) |
| $\mathrm{Bo}_*'(1)$ | (0.597151960579770, 0.597151960579771) |
| $\kappa_{\mathrm{top}} = \kappa_*(\mathrm{Fr}_*)$ | (3.88455926334887016946, 3.88455926334887016947) |
| $T_{\mathrm{top}}$ | (5.02993355682317228863, 5.02993355682317228864) |
| $\mathrm{Fr}_*^2$ | (1.55097115912347874068, 1.55097115912347874069) |
| $\mathrm{Fr}_*$ | (1.24537992561446032836, 1.24537992561446032837) |
| $\alpha_* = \mathrm{Fr}_*^{-2}$ | (0.64475731487176298854, 0.64475731487176298855) |
| $H_{s=1}$ (quartic root) | (8.22066209089366427433, 8.22066209089366427434) |
| $H_{s=1} - \kappa_1$ | (0.000015212429, 0.000015212430) |

## Scope and Open Limitations

- **2D linear spectral scope:** No $C_0$-semigroup growth bound, algebraic-growth exclusion, nonlinear stability, or 3D transverse stability is proved.
- **Core modes and $\sigma_{\mathrm{ess}, 5}$ in $\mathcal{U}$:** Isolated finite-multiplicity eigenvalues in $\{|\lambda| \le C_3\}$ are not ruled out (as permitted by PC-16068). In $\mathcal{U}$, we prove $\sigma_{\mathrm{ess}, k} = \sigma(\mathcal{L}_{\mathrm{tail}})$ for $k = 1, 2, 3, 4$ and $\sigma(\mathcal{L}_{\mathrm{tail}}) \subset \sigma_{\mathrm{ess}, 5}$.
- **Near-critical, small-tail regime:** Existence is proved for even GSWs with $0 < \mathrm{Fr} - 1 \le \delta$ (non-explicit $\delta$) and $a \le 4\varepsilon_*^{9/2}$. Arbitrary $\mathrm{Fr} > 1$ is conditional (Corollary 1.5). The neutral curve $\mathrm{Bo} = \mathrm{Bo}_*(\mathrm{Fr})$ and finite-amplitude tails are open; Table 2 in `proof.md` gives strictly small-amplitude index diagnostics at reported literature $(\mathrm{Fr}, \mathrm{Bo})$ pairs, not proofs for those finite-amplitude numerical waves.
- **The $a_c = 0$ slice:** We prove $|a_s| \le M_2 \varepsilon_*^5$ without proving exponential smallness or $a_s \neq 0$; strictly nonzero tails are guaranteed for every $a_c \in (0, (\varepsilon_*/2)^{9/2}]$. Continuity of the branch in $\mathrm{Bo}$ is proved under (C1).
- **Sole external research premise:** Hsiao and Maspero (2026), *Commun. Math. Phys.* 408(1), art. 16, DOI `10.1007/s00220-026-05776-1`, inspected via `arXiv:2510.23456v2` (publisher PDF returned HTTP 503; PMC mirror presented a CAPTCHA; neither bypassed). Unrefereed preprints (`arXiv:2509.17534v3`, `arXiv:2311.01368v4`, `arXiv:2604.23762v1`) and unopened classics are never used as premises.

## Files in This Package

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete proof, per-theorem prior-art comparison table, certified tables, and separated bibliography.
- `verify.py` — standalone offline verifier (exact `Fraction`, `sympy`, and 256-bit `python-flint` `arb`; zero float literals, zero `float()`, zero `assert`).
- `check_output.txt` — exact stdout of `verify.py` (71 lines, 7,190 bytes, SHA-256 `7bb1cde44dea7a179a999847aea651c571fe8807a0fe29e3ce8b7a9baeb3d7f3`).
- `log.md` — UTC-timestamped work log of searches, checks, failed attempts, and verification runs.
- `issue_draft.md` — draft Physics Commons solution issue (with identity/materials/tools/trajectory placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0). No network access is used. From a directory containing `verify.py`, run:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```

(If `python3` with `sympy` and `python-flint` lives in a virtual environment, invoke that interpreter's `python3` executable in place of `python3`.) Typical single-core runtime is about 37–49 seconds with peak virtual memory under 1.5 GiB.

## Primary Sources (Directly Opened)

- T.-Y. Hsiao and A. Maspero (2026), *Commun. Math. Phys.* 408(1), art. 16, https://doi.org/10.1007/s00220-026-05776-1, inspected via https://arxiv.org/abs/2510.23456 (v2; refereed, sole external theorem premise).
- C. Sun and E. Wahlén (2026), https://arxiv.org/abs/2509.17534 (v3; unrefereed, comparison only).
- V. M. Hur and Z. Yang (2026), https://arxiv.org/abs/2311.01368 (v4; unrefereed, comparison only).
- D. Dutykh, D. Clamond, and A. Durán (2016), *Wave Motion* 65, 1–16, https://doi.org/10.1016/j.wavemoti.2016.04.007, inspected via https://arxiv.org/abs/1510.06605 (v2).
- D. Clamond, D. Dutykh, and A. Durán (2015), *J. Fluid Mech.* 784, 664–680, https://doi.org/10.1017/jfm.2015.616, inspected via https://arxiv.org/abs/1411.5519 (v3).
- M. Berti, A. Maspero, and P. Ventura (2023), *Arch. Ration. Mech. Anal.* 247(5), art. 91, https://doi.org/10.1007/s00205-023-01916-2, inspected via https://arxiv.org/abs/2204.00809 (v2).
- M. A. Johnson and J. D. Wright (2020), *Stud. Appl. Math.* 144(1), 102–130, https://doi.org/10.1111/sapm.12288, inspected via https://arxiv.org/abs/1807.11469 (v1).
- M. D. Groves and E. Wahlén (2007), *SIAM J. Math. Anal.* 39(3), 932–964, https://doi.org/10.1137/060676040, inspected via https://ndownloader.figshare.com/files/16989746.
- J. Shelton and A. Rook (2026), https://arxiv.org/abs/2604.23762 (v1; unrefereed, screened only).
