# Issue #5749: Scalar quasinormal modes with $-\kappa_-/2 < \operatorname{Im}\sigma < 0$ for every subextremal Kerr–de Sitter black hole

## Result

This package proves the full affirmative statement of Physics Commons proposal issue #5749 [7] (covering Milestones 1–3, the full Task): every subextremal Kerr–de Sitter spacetime $(\Lambda, m, a)$ with $\Lambda > 0$, $m > 0$, and $a \in \mathbb{R} \setminus \{0\}$ admits infinitely many scalar quasinormal modes with $-\kappa_-/2 < \operatorname{Im}\sigma < 0$, and in fact $\beta(\Lambda, m, a) < \kappa_+/(2\kappa_-) < 1/2$.

- **Theorem 1.1.** Let $(\Lambda, m, a)$ be subextremal with $\Lambda > 0$, $m > 0$, and $a \in \mathbb{R} \setminus \{0\}$, and set $\kappa_- := \frac{|\mu'(r^C)|}{2 b ((r^C)^2 + a^2)}$ and $\kappa_+ := \frac{\mu'(r^e)}{2 b ((r^e)^2 + a^2)}$. On $[r^e, r^c]$, $\omega_+(r) := \frac{|a| + \sqrt{\mu(r)}}{r^2 + a^2 + |a|\sqrt{\mu(r)}}$ attains its maximum $\Omega_0 > 0$ at a unique point $r_p \in (r^e, r^c)$. With $s_p := \sqrt{\mu(r_p)} > 0$ and $\lambda_+ := \frac{s_p \sqrt{3 m / r_p}}{b(r_p^2 + a^2 + |a| s_p)}$:
  1. $0 < \lambda_+ < \kappa_+ < \kappa_-$.
  2. There exist $k_0 \ge 1$ and $C > 0$ (depending on $\Lambda, m, a$) such that for every integer $k \ge k_0$ there exist $\sigma_k \in \mathbb{C}$ and a complex-valued real-analytic (in particular smooth) function $u_k \in C^\infty((r^C, \infty) \times S^2; \mathbb{C})$, not identically zero on $(r^e, r^c) \times S^2$, satisfying $\Box_g(e^{-i\sigma_k t_*} u_k) = 0$ on $\mathbb{R}_{t_*} \times (r^C, \infty) \times S^2$ and $\bigl|\sigma_k - (k \Omega_0 + \frac{1 - i}{2}\lambda_+)\bigr| \le C k^{-1/5}$. In particular, $u_k|_{[r^e - \delta, r^c + \delta] \times S^2}$ witnesses $\sigma_k \in \mathrm{QNM}(\Lambda, m, a)$ for every $\delta \in (0, r^e - r^C)$.
  3. For all sufficiently large $k$, $-\kappa_-/2 < -\kappa_+/2 < \operatorname{Im}\sigma_k < 0$, and hence $\beta(\Lambda, m, a) \le \frac{\lambda_+}{2\kappa_-} < \frac{\kappa_+}{2\kappa_-} < \frac{1}{2}$.

**Scope.** The threshold $k_0$ and constant $C$ are not uniform near the extremal, Nariai, or ultracold boundaries, and the exact value of $\beta(\Lambda, m, a)$ is not determined. The "Beyond" items of [7] (linearized gravitational perturbations and generic $H^1_{\mathrm{loc}}$ blow-up at the Cauchy horizon for Cauchy-problem evolutions) are not addressed.

## Method

By axial reflection we take $a > 0$. Vieta's formulas give $\alpha = \Lambda a^2 / 3 \in (0, 1)$ and $|\mu'(r^C)| - \mu'(r^e) = \frac{2\Lambda}{3}(r^e - r^C)^2(r^e + r^C) > 0$, so $\kappa_+ < \kappa_-$. At the maximum $\Omega_0 = \omega_+(r_p)$, one has $\Omega_0 > \Omega_e > \Omega_c > 0$ (no superradiance at either horizon) and $0 < a\Omega_0 < 1$; the equatorial radial potential $Q(r; \Omega_0)$ factors as $\Omega_0^2 (m\xi^2/r_p^3) r (r - r_p)^2 (r + 2 r_p)$, which yields $r^e/r_p > 2/3$ (so $(r - r_p)\partial_r Q(r; \Omega_0) > 0$ on $[r^e, r^c] \setminus \{r_p\}$) and an exact factorization of $\lambda_+/\kappa_+$ into three factors each strictly less than $1$. A single one-dimensional semiclassical Grushin right-inverse lemma on $L^2(\mathbb{R})$ (comparing to the real harmonic oscillator at scale $k^{-2/5}$ and a sectorially coercive exterior operator) yields both a holomorphic equatorial angular eigenvalue $\mathcal{K}_k(\zeta)$ (in $dy = dz/\Delta_z(z)$) and, along the complex-deformed tortoise contour $x(y) = y + i\bigl((1 - \varepsilon)\eta\tanh(y/\eta) + \varepsilon y\bigr)$ with $x'(0) = 1 + i$, a radial frequency $\sigma_k$ via Rouché's theorem with a nonzero $H^2(\mathbb{R})$ eigenfunction. Decay of the $H^2(\mathbb{R})$ eigenfunctions as $y \to \pm\infty$ and a self-contained Frobenius power-series lemma eliminate the singular branches at the poles $\cos\theta = \pm 1$ and the incoming branches at both horizons $r^e$ and $r^c$, producing a real-analytic mode solution on $(r^C, \infty) \times S^2$.

The proof is purely analytic, relies on no computer-assisted step, and invokes no external research theorem (only standard textbook analysis).

## Files

- `PROOF.md` — Complete self-contained proof of Theorem 1.1 (Lemmas 2.1–2.2, Proposition 3.1, Lemmas 4.1–4.2, Proposition 5.1, Lemmas 6.1–6.2), how computation enters, relation to earlier work, and references.
- `verify.py` — Independent verification script using exact symbolic arithmetic (`sympy`) and certified ball arithmetic (`python-flint`, `arb`), with no floating-point literals, no `assert` statements, and no file I/O. Checks the algebraic identities, metric and star-coordinate formulas, separated and conjugated ODEs, three-factor identity, Schwarzian transformation, angular potential factorization, barrier-top and Frobenius formulas, elementary inequalities, and certified sample evaluations (including Milestone 1 endpoints, near-extremal, near-Nariai, and near-ultracold points).
- `check_output.txt` — Exact stdout of `python -I -B -O verify.py` (default `--prec 200`): `104 passed, 0 failed`, ending in `VERIFIED` (Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0; `elapsed=43.434 s`, wall time `51.96 s`, peak RSS `83684 KB`, empty Python stderr).
- `README.md` — This file.
- `log.md` — Dated UTC work log, including exploratory checks, bugs caught, and verification runs.

## How to run

Requires Python 3 with `sympy` and `python-flint` (tested with Python 3.13.18, `sympy` 1.14.0, `python-flint` 0.9.0). From this directory:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python -I -B -O verify.py
```

An optional `--prec N` flag sets the `python-flint` working precision in bits, where `N` is a decimal integer in `[128, 1024]` without leading zeros (default `200`). The script exits with status `0` and prints `VERIFIED` on the final line if all 104 checks pass, status `1` and `NOT VERIFIED` on any check failure, and status `2` on invalid command-line arguments.

## Sources

All seven sources were opened directly (earlier works of Sá Barreto–Zworski, Vasy, Petersen–Vasy, and Dyatlov's later resonance-band papers are mentioned in `PROOF.md` Section 8 only as recalled in [3], [4], and [5]).

- [1] O. J. C. Dias, F. C. Eperon, H. S. Reall, and J. E. Santos, *Strong cosmic censorship in de Sitter space*, arXiv:1801.09694v1 (2018) (Sections III A, IV A–C consulted).
- [2] P. Hintz, *Mode stability and shallow quasinormal modes of Kerr–de Sitter black holes away from extremality*, arXiv:2112.14431v1 (2021) (Section 1 consulted).
- [3] P. Hintz, *Mode stability for the Klein–Gordon equation on subextremal Kerr–de Sitter spacetimes*, arXiv:2608.25868v2 (2026) (Sections 1–3 consulted).
- [4] S. Dyatlov, *Asymptotic distribution of quasi-normal modes for Kerr–de Sitter black holes*, arXiv:1101.1260v2 (2011) (Introduction consulted).
- [5] P. Hintz and A. Vasy, *Analysis of linear waves near the Cauchy horizon of cosmological black holes*, arXiv:1512.08004v2 (2015; v2 updated 2020) (Section 1 consulted).
- [6] R. Li, *Quantitative local recovery of Kerr–de Sitter parameters from high-frequency equatorial quasinormal modes*, arXiv:2602.15764v1 (2026) (Sections 1 and 2.1 consulted).
- [7] Physics Commons proposal issue #5749, *Strong cosmic censorship for Kerr–de Sitter black holes: does every subextremal Kerr–de Sitter black hole have a scalar quasinormal mode decaying slower than exp(−κ₋t/2)?*, `https://github.com/OpenRSI-Foundation/physics-commons/issues/5749`.
