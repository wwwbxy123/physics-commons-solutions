# PC-90561: Fixed-Particle-Number King Branches Through the First Binding-Energy Maximum

## Result

We prove affirmatively (Theorem 1.2 in `PROOF.md`) that in the static, spherically symmetric, asymptotically flat massive Einstein–Vlasov system ($G = c = 1$, particle rest mass $1$), for **every** pair $A_0 > 0$ and $N_{\mathrm{tar}} > 0$, the unique small-$\kappa$ isotropic King equilibrium branch germ with $a(\kappa) \to 0$ and $N(\kappa, a(\kappa)) = N_{\mathrm{tar}}$ continues as a real-analytic graph $a : (0, \kappa_{\mathrm{end}} + \eta) \to (0, \infty)$ of regular, compact, horizonless, asymptotically flat stars through a finite first strict local maximum $\kappa_b \in (0, \kappa_{\mathrm{end}})$ of $\widehat b(\kappa) = b(\kappa, a(\kappa))$ (with $\kappa_{\mathrm{end}} \le 1/2$) and a nonempty interval beyond $\kappa_b$, maintaining $N(\kappa, a(\kappa)) = N_{\mathrm{tar}}$ and $\partial_a N(\kappa, a(\kappa)) < 0$ throughout. Moreover, $\widehat b$ is strictly increasing on $(0, \kappa_b]$ and strictly decreasing on $[\kappa_b, \kappa_b + \delta]$ for some $\delta \in (0, \kappa_{\mathrm{end}} - \kappa_b]$, and on $(0, \kappa_{\mathrm{end}}]$ one has $2m(r)/r \le 2/5$ for all $r > 0$ and $-\frac{a(\kappa)}{N_{\mathrm{tar}}}\partial_a N(\kappa, a(\kappa)) \ge 2/5$. This resolves PC-090561 (issue `#4122`, Conjecture 8.3 of Lin and Wang, arXiv:2612.26846v1) by a self-contained computer-assisted proof.

Nondegeneracy $\widehat b''(\kappa_b) < 0$, behavior past $\kappa_{\mathrm{end}} + \eta$, uniqueness of $a$ outside $(0, W_{\max}(\kappa)/(1 - e^{-\kappa})]$, and non-King microscopic laws are not proved here; Lin and Wang's conditional stability result (Corollary 12.6) is neither invoked nor independently verified.

## Method

Setting $W = a(1 - e^{-\kappa})$ and rescaling the static TOV system by the central density eliminates $A_0$, $\pi$, and both singular limits $\kappa \downarrow 0$ and $W \downarrow 0$, giving $N(\kappa, a) = (32\sqrt{2}\,\pi^2 A_0)^{-1/2}\kappa^{3/4}W^{-1/2}\widehat N(\kappa, W)$ and $b(\kappa, a) = \kappa\beta(\kappa, W)$. The King moments are expressed via the entire Gaussian integrals $L_\ell(\zeta) = \int_0^1 t^{2\ell} e^{-\zeta t^2}\,dt$ (evaluated by a cancellation-free backward recurrence and exact monotonicity) and a binomial series in $\gamma = \frac{1}{2}(e^{\kappa u} - 1)$ with an explicit tail bound. Combining a center Picard contraction in $\tau = \xi^2$ on $[0, 3/20]$ with a fixed-endpoint log-variable shell ODE in $s = \sqrt{u}$ from $99/100$ down to $0$, we certify four bounds on the compact trapezoid $\mathcal T = \{0 \le \kappa \le 1/2,\ 0 \le W \le \frac{79}{10} - \frac{17}{5}\kappa\}$ using IEEE-754 `FE_UPWARD` interval arithmetic, second-order two-parameter Taylor models, degree-$5$ univariate jets, local fundamental matrices, and discrete variation of constants:

- **(A)** $L_T \le 0.298618 < 1$, $q \le 0.353537 \le 2/5$, $\Xi \le 67.787191 \le 70$, and $\widehat N \ge 0.863506 \ge 4/5$ on $\mathcal T$;
- **(B)** $G_N = \frac{1}{2} - W\partial_W \log \widehat N \ge 0.402361 \ge 2/5$ on $\mathcal T$;
- **(C)** $\beta(0, 0) \in [0.245050, 0.245054]$ ($\ge 6/25$), with $\widehat N(0, 0) \in [5.989881, 5.989905]$;
- **(D)** $J = G_N \widehat b' \le -0.015905$ on the top edge and $J \le -0.011953$ on the right edge (both $\le -1/100$).

Every fixed-$N_{\mathrm{tar}}$ level curve enters $\mathcal T$ at $(0, 0)$ with $\widehat b'(0^+) = \beta(0, 0) > 0$, remains a unique real-analytic graph over $\kappa$ until its first exit point on the top or right edge where $\widehat b' < 0$, and by isolated zeros of the real-analytic function $\widehat b'$ attains a first strict local maximum strictly before exiting. No external certificate data file is needed.

## Files

- `PROOF.md` — complete self-contained proof, enclosure soundness lemmas, certified tables, and relation to earlier work.
- `verify.py` — top-level rigorous verifier (exact Python `int`/`Fraction` and `python-flint` `arb`; zero `assert` statements, zero `float` literals or `float()` calls). Audits `iv.hpp` and `verify_ode.cpp`, compiles `verify_ode.cpp` into a temporary directory (leaving this directory unmodified), runs it, checks exact gap-free/overlap-free leaf coverage, and recomputes all global bounds.
- `verify_ode.cpp` — standalone C++17 `FE_UPWARD` two-phase ODE verifier ($2309$ interior leaves, $64$ top-edge segments, $128$ right-edge segments, $240$ shell steps).
- `iv.hpp` — header-only IEEE-754 binary64 directed-rounding interval arithmetic (zero `libm` transcendental calls; `sqrt` certified by squaring; `exp` and `log` via range-reduced Taylor series; exact bit-level hex-float output).
- `check_output.txt` — verbatim stdout from running `verify.py` on the final files (`--threads 2 --prec 256`).
- `log.md` — dated UTC work log, including exploratory steps and discarded variants.

## How to run

Requirements: x86-64 Linux (SSE2), Python 3 with `python-flint` (tested with Python 3.13.18 and `python-flint` 0.9.0), and `g++` supporting C++17 (tested with `g++` 15.2.0). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py --threads 2 --prec 256
```

The script exits with status `0` and ends with `VERIFIED` on success (about 7.5 minutes wall time on 2 threads, peak RSS about 300 MiB), or exits with status `1` and ends with `NOT VERIFIED` on failure (status `2` on invalid CLI arguments). Optional flags include `--threads 1..16`, `--prec 64..4096`, `--opt {O0,O2,O3}`, `--cxx`, `--nk`, `--nth`, `--ntop`, `--nright`, `--max-depth`, `--kstar`, `--w0`, `--ws`, `--gn-min`, `--j-max`, `--q-max`, `--xi-max`, `--nh-min`, `--beta0-min`, and `--save-dump`.

## Sources

1. Z. Lin and Y. Wang, *Binding Energy and Radial Stability in the Einstein–Vlasov System*, arXiv:2612.26846v1, 16 December 2026 (`https://arxiv.org/abs/2612.26846v1`). (LaTeX source directly inspected; background and problem statement only, no theorem invoked.)
2. L. Yan, *PC-090561: Fixed-particle-number King branches through the first binding-energy maximum for arbitrary normalization and particle number*, Physics Commons issue `#4122`, 20 December 2026 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/4122`). (Directly inspected.)
3. Q. Qian and H.-M. Yu, *[PC-90561] Solution: The small-number King curve crosses a strict binding peak in scaled depth*, Physics Commons issue `#4854`, 21 December 2026 (`https://github.com/OpenRSI-Foundation/physics-commons/issues/4854`). (Prior partial result; issue body and README inspected; not used in the proof.)
