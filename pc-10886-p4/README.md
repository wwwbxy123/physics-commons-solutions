# PC-10886 (3D Ising block P4): Explicit anomalous-decay exponent $\eta_0 = 10^{-11}$

**Problem:** PC-10886 — *Exact leading operator data of the three-dimensional Ising conformal theory* (3D Ising collection, block P4: *Proof*).  
**Claim:** `partial result`.  
**Checker verdict:** `no checking program for this problem`.

## Summary of results

For the isotropic nearest-neighbour Ising ferromagnet on $\mathbb{Z}^3$ (each unordered nearest-neighbour edge weighted by $\beta \ge 0$), with $\eta_0 = 10^{-11}$, we prove explicit lattice bounds with no scaling-limit, conformal-invariance, exponent-existence, or unrefereed-preprint premises:

- **Theorem 1** (zero external premises, free-boundary state $\mu_\beta$, $\frac{1}{6} \le \beta_\chi \le \frac{13}{16}$):
  - For all $0 \le \beta \le \beta_\chi$ and real $1 \le r \le R$: $B_{\beta, R} / B_{\beta, r} \le 5 \times 10^{14} (R/r)^{1 - 2\eta_0}$ and $B_{\beta, R} \le 2 \times 10^7 R^{1 - 2\eta_0}$.
  - For all $0 \le \beta \le \beta_\chi$ and real $R \ge 1$: $\chi_{\beta, R} \le 1024 R^{2 - \eta_0}$.
  - For all $0 \le \beta \le \beta_\chi$ and $x \in \mathbb{Z}^3$: $G_\beta(x) \le 1600 (1 + \lVert x \rVert_\infty)^{-(1 + \eta_0)}$.
  - For all $0 \le \beta < \beta_\chi$, $q \in [-\pi, \pi]^3 \setminus \{0\}$, and $t \in (0, 1]$: $F_\beta(q) \le 240 \lVert q \rVert_2^{-(2 - \eta_0)}$ and $f_\beta(t) \le 8 t^{-(2 - \eta_0)}$.
- **Theorem 2** (zero external premises):
  - *(a) Correlation lengths:* For $0 \le \beta < \beta_\chi$, $\chi(\beta) \ge (6(\beta_\chi - \beta))^{-1}$, $\chi(\beta) \le 32 \max(1, \xi_2(\beta))^{2 - \eta_0}$, and $\xi_2(\beta) \le \xi_{\mathrm{exp}}(\beta)$; for $0 < \beta_\chi - \beta \le \frac{1}{192}$, $\xi_{\mathrm{exp}}(\beta) \ge \xi_2(\beta) \ge \frac{1}{14}(\beta_\chi - \beta)^{-1/(2 - \eta_0)}$ with $\frac{1}{2 - \eta_0} = \frac{100000000000}{199999999999}$.
  - *(b) Critical isotherm:* For $0 \le \beta \le \beta_\chi$ and $h \in (0, 1]$, $0 \le m_{\mathrm{f}}(\beta, h) \le m_+(\beta, h) \le 10^6 h^{(1 + \eta_0)/(5 - \eta_0)}$ with $\frac{5 - \eta_0}{1 + \eta_0} = \frac{499999999999}{100000000001} = 5 - \frac{6}{10^{11} + 1}$. Hence $m_+(\beta, 0) = 0$ on $[0, \beta_\chi]$ and $\beta_\chi \le \beta_c$.
  - *(c) Block-spin large deviations:* For $0 \le \beta \le \beta_\chi$, nonempty finite $I \subset \mathbb{Z}^3$, and $v \in (0, 1]$, $\mu_\beta(\sum_{x \in I} \sigma_x \ge v \lvert I \rvert) \le \exp(-10^{-32} \lvert I \rvert v^{6/(1 + \eta_0)})$ with $\frac{6}{1 + \eta_0} = \frac{600000000000}{100000000001}$.
- **Corollary 1.1** (using only peer-reviewed [DCT16, Theorem 2.1(2)] and [ADCS15, Proposition B.1]): $\beta_\chi = \beta_c$, $\mu_\beta$ is the unique zero-field infinite-volume Gibbs state for all $0 \le \beta \le \beta_c$, and $\underline{\eta} \ge 10^{-11}$, $\underline{\nu}_{\mathrm{exp}} \ge \underline{\nu}_2 \ge \frac{100000000000}{199999999999} > \frac{1}{2} + 2.5 \times 10^{-12}$, and $\overline{\delta} \le \frac{499999999999}{100000000001}$.

**Scope and scale comparison:** The exponent $\eta_0 = 10^{-11}$ is far below the conditional bound $\eta > 1/400 = 2.5 \times 10^{-3}$ of Shmalo (`10.5281/zenodo.25604724`, which assumes a conformally covariant scaling limit with a positive conformal-block expansion and the one-bubble inequality) and the numerical conformal-bootstrap value $\eta = 0.036297612(48)$ of Chang et al. (`arXiv:2411.15300v2`). This work does not prove exact CFT data, existence of critical exponents, a scaling limit, conformal invariance, universality, or $\eta < 1/2$, and it is not formalized in Lean.

## Method

We combine: (1) a record-scale maximizer of $u^{2\eta_0} T_\beta(u)$ on $[r, \infty)$ with $L_0 = 10^{100}$, $M_0 = 10^{42}$, $K = 10^6$; (2) explicit Fourier Coulomb bounds from axial and face-diagonal concavity of $1/F_\beta$ in $2(1 - \cos q)$ (proved directly from $G_\beta \in \ell^1$) and position-space Coulomb bounds via a four-fold discrete box convolution and MMS monotonicity; (3) a self-contained re-proof of Huang's three-pairing one-bubble inequality ($\kappa_b = (1 + 1/\sqrt{3})/3$) applied to a $C^4$ logarithmically cut-off Plummer probe ($\varepsilon = e^{-20}$, $L_{\mathrm{out}} = 10^4$) and three disjoint collinear segment averages, with the 6D bubble denominator bounded using a 127-element exact rational anisotropic-Gaussian majorant (`gauss_cert.json`) and the negative-part inner rim bounded via Ptolemy's identity; and (4) a two-shell ($\rho_1 = e^{-20}, \rho_2 = e^{-11}$), four-wedge reflection-positivity upper bound with Newman's six-point inequality. At $\eta_0 = 10^{-11}$, the certified contradiction is $\mathrm{LHS} \ge 0.0138427786 > 0.0121611929 \ge \mathrm{RHS}$ (ratio $\approx 1.1383$, squared ratio $\approx 1.2957$). Theorem 2(b)–(c) re-proves Section 5 of Li–Mei–Xia (`arXiv:2612.27027v2`) with explicit constants.

## Files

- `proof.md` — Complete, self-contained proof, per-statement prior-art comparison table (Section 1.5), and references (Section 8).
- `verify.py` — Standalone offline verifier using only Python standard library (`int`, `fractions.Fraction`) and `python-flint` (`arb`, `arb_mat`, `fmpq`); zero floating-point literals, zero `float()` calls, zero `assert` statements, plus 10 fail-closed negative controls.
- `gauss_cert.json` — Exact rational anisotropic-Gaussian majorant certificate (127 basis elements, `scale = 10000000`, 6,134 bytes, SHA-256 `5be542074a44a3383724d58fbc0b0a0184cd4f84783466cf9311dcaf40cc49a8`).
- `check_output.txt` — Exact captured stdout of `verify.py` at default 128-bit precision (stderr empty, exit code 0).
- `log.md` — UTC-timestamped work log, prior-art sweep record, and verification history.
- `issue_draft.md` — Submission issue draft for Physics Commons (with placeholders for identity/materials/tools/trajectory and unchecked consent boxes).
- `README.md` — This file.

## Sources

The only external theorem premises are [DCT16] (`arXiv:1502.03050v3`, Theorem 2.1(2); CMP 343, 725–745, 2016; Correction CMP 359, 821–822, 2018) and [ADCS15] (`arXiv:1311.1937v3`, Proposition B.1; CMP 334, 719–742, 2015), used only in Corollary 1.1. All other sources (including unrefereed December 2026 preprints and classic papers whose results are re-proved in `proof.md`) are listed with full metadata and separation of opened vs. unopened items in `proof.md` Section 8.

## Offline reproduction

Requires Python 3.10+ (tested on Python 3.13.18) and `python-flint` (tested on `0.9.0`). From the directory containing `verify.py` and `gauss_cert.json`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -I -B verify.py
```

Optional flags: `--prec <bits>` (default `128`, minimum `96`; also checked at `256`) and `--cert <path>` (default: sibling `gauss_cert.json`). Expected final line: `ALL CHECKS PASSED`, with stdout matching `check_output.txt` and empty stderr (approximately 31 s single-core CPU time and ~154 MB peak RSS at `prec=128`).
