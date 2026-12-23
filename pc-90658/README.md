# PC-90658: Upper bound $\xi_3(1, 1) \le 89/100$

## Result

We prove that the three-dimensional Brownian intersection exponent satisfies

$$\xi_3(1, 1) \le \frac{89}{100} = 0.89$$

(certified upper bound `0.889264040`, via $\xi_3(1, 30) \ge 4.100606887$ and the known exact value $\xi_3(1, 2) = 1$). This resolves Milestone 1 (the main success condition $\xi_3(1, 1) \le 0.90$) of PC-90658, improving on the previous explicit bound $\xi_3(1, 1) \le 1 - \frac{-\log(1 - 1/1800)}{4\log 4} \approx 0.9999$ of Liu (arXiv:2609.18643). As immediate consequences, the Hausdorff dimension of three-dimensional Brownian cut points is at least $1.11$, and the growth exponent $\beta$ of three-dimensional loop-erased random walk satisfies $\beta \ge 1.11$. Milestones 2 ($\le 0.80$) and 3 ($\le 0.70$) remain open.

## Method

A deterministic log-polar Agmon inequality bounds the avoidance probability $Q_{R_N}(W)$ by a product over $N$ concentric shells of logarithmic thickness $H = 2$ in terms of the mixed Neumann–Dirichlet bottom eigenvalues on $[0, 2] \times S^2$. Each shell eigenvalue is bounded below by a shifted Neumann Green energy $E_{\lambda_G}(\rho)$ ($\lambda_G = 3/20$) of the weighted occupation measure with weight $w(z) = (1 - (z - 1)^4)^2$; by the skew-product representation of $W$, the shell energies are i.i.d. An adaptive $\alpha(\gamma)$ Jensen inequality and joint log-convexity reduce the upper tail $\mathbb{P}(E^{\mathrm{int}} > e)$ to upper bounds on a single-pole Feynman–Kac partition function $Z^{(M)}(\alpha, \beta)$ at five pairs $(\alpha, \beta)$ plus 15 one-dimensional points at $\alpha = 0$. Exact time-reversal under the finite measure $e^z \, dz \, d\phi$ factors $Z^{(M)}(\alpha, \beta)$ into two axisymmetric elliptic boundary-value problems, which are bounded above by 80 explicit WKB–Legendre + cusp + Plummer supersolutions certified via IEEE-754 `FE_UPWARD` interval arithmetic with first-order forward-mode automatic differentiation (`Jet3`) and `python-flint` `arb` ball arithmetic. Interpolating between $\lambda = 1$, $2$, and $30$ by Hölder's inequality gives the bound on $\xi_3(1, 1)$.

## Files

- `PROOF.md` — complete self-contained proof, soundness of the verification, certified numerical tables, and relation to earlier work.
- `verify.py` — top-level rigorous verifier (exact Python `int`/`Fraction` + `python-flint` `arb`; zero `assert` statements, zero `float` literals or `float()` calls). Compiles `verify_pde.cpp` into a temporary directory and leaves this directory unmodified.
- `verify_pde.cpp` — standalone C++17 `FE_UPWARD` `Jet3` 3D PDE and positivity verifier (adaptive bisection in near-pole and far coordinates).
- `iv.hpp` — header-only IEEE-754 binary64 directed-rounding interval arithmetic and `Jet3` library (zero `libm` transcendental calls; all constants and Taylor-remainder bounds are checked by `verify.py`).
- `certificate.txt` — exact integer-only supersolution certificate (80 supersolutions across 5 $(\alpha, \beta)$ points and 8 dyadic $z_0$-segments; no floating-point tokens).
- `check_output.txt` — verbatim stdout from running `verify.py` on the final files.
- `log.md` — dated UTC work log, including failed and abandoned attempts.

## How to run

Requirements: x86-64 Linux (SSE2), Python 3 with `python-flint` (tested with Python 3.13 and `python-flint` 0.9.0), and `g++` supporting C++17 (tested with `g++` 15.2.0). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  python3 -I -B -O verify.py --threads 2
```

The script exits with status `0` and ends with `VERIFIED` on success (runtime about 18 minutes on 2 threads, peak memory well under 1 GB), or exits with status `1` and ends with `NOT VERIFIED` on any failure. Optional flags: `--prec` (64–1024, default 128), `--target P/Q` (override $\xi_{\mathrm{claim}}$), `--s-exp P/Q` (override $s > 2$), `--r-cut P/Q` (dyadic in $(0, 1]$, default `1/2`), `--max-boxes N`, `--threads 1..16`, `--cxx`.

## Sources

1. R. Liu, *An explicit lower bound for the growth exponent of three-dimensional loop-erased random walk*, arXiv:2609.18643 (2026). (Directly inspected; also the secondary source for the cited results of Lawler 1989/1996/1998, Burdzy–Lawler 1990, and Shiraishi 2018.)
2. Y. Gao, X. Li, R. Liu, and W. Qian, *Non-existence of several random fractals in Brownian motion and Brownian loop soup*, arXiv:2507.20324 (to appear in *Ann. Probab.*). (Directly inspected, Section 2.4.)
3. Q. Qian and H.-M. Yu, open unreviewed concurrent submission `OpenRSI-Foundation/physics-commons#5451` (2026-12-23), claiming the partial bound $\xi_3(1, 1) \le 0.98$. (Issue body inspected; not used in the proof.)
