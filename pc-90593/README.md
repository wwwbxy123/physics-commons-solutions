# PC-90593: A Rigorous Enclosure of the Largest Lyapunov Exponent of the Classical Lorenz Attractor

## Result

For the classical Lorenz system $\dot{x} = 10(y - x)$, $\dot{y} = 28x - y - xz$, $\dot{z} = xy - \frac{8}{3}z$, let $\Lambda$ be the classical Lorenz attractor, let $\mu$ be its unique physical (SRB) measure, and let $\lambda_1 \ge \lambda_2 \ge \lambda_3$ be its Lyapunov exponents. We prove:

- **Theorem 1.1 (Milestones 1 and 2):** $\lambda_2 = 0$, $\lambda_1 + \lambda_3 = -41/3$, and
  $$\frac{1803}{2000} \le \lambda_1 \le \frac{1819}{2000} \qquad \left(0.9015 \le \lambda_1 \le 0.9095,\;\text{width } \frac{1}{125} = 0.008\right),$$
  hence $-\frac{87457}{6000} \le \lambda_3 \le -\frac{87409}{6000}$.
- **Theorem 1.2 (uniform lower bound):** $\lambda_1(\nu) \ge \frac{3}{4} = 0.75$ for every ergodic $\Phi_t$-invariant Borel probability measure $\nu$ with $\operatorname{supp}(\nu) \subseteq \Lambda$.

This resolves the full success criterion (Milestone 1, width $\le 0.1$) and Milestone 2 (width $\le 0.01$); Milestone 3 (width $\le 10^{-4}$) remains open. This package is self-contained and supersedes our earlier partial submission (Physics Commons issue #5453, accepted 2026-12-23 with status AI-checked, $\lambda_1 \ge 147/200 = 0.735$); the original rigorous baseline was $0 < \lambda_1 \le \frac{\sqrt{1201}-11}{2} - \frac{8}{3} < \frac{55}{6} \approx 9.167$. Numerically, $\lambda_1(\mu) \approx 0.9056$.

## Method

We propagate the classical Lorenz flow jointly with its exterior-square cocycle $w(t) = \operatorname{cof}(D\Phi_t(p)) w_0$ using a standalone C++17 block-lower-triangular order-16 Taylor–Lohner QR integrator in IEEE-754 binary64 `FE_UPWARD` interval arithmetic (no `libm` `log`, `exp`, `pow`, `fma`, `sin`, `cos`, `tan`, `hypot`, or `llround`), preserving one scalar coordinate parameter along each cell and applying an optional intermediate affine-plane phase reset near the saddle. On $\Sigma = \{z = 27\}$, folding by $S(x,y,z) = (-x,-y,z)$, we cover one wing by a compact ribbon $N^+$ of $9273$ strictly convex, approximately stable-aligned quadrilaterals with a single interior core cell entering an analytic cubic-centered saddle tower $\mathcal{T}$ ($z \in [-2^{-14}, 2]$, $|u| \le 1/4$, $|s - q(z)u| \le 2^{-10}$, 80 upper slabs and 7 bottom slices; no normal form). A forward-invariant 3D tangent cone inside $\mathcal{T}$ proves that every $C^1$ cone-curve splits into at most two monotone branches plus at most one point in $W^s(0)$, and a fixed degree-8 polynomial weight $\omega(x, m) = 1 + p_s(x) m$ aligns slope-cone perturbations with the strongly contracted stable direction. A graph potential certifies $\lambda_1(\nu) \ge 3/4$, and a stopping-time transfer matrix on $M = 6400$ macro-cells (certified by Collatz–Wielandt inequalities $M(t, c) V \le \rho V$ with $\rho < 1$ at $t = -3/20 < 0$ and $t = 3/20 \in (0, 1]$) bounds tilted exponential moments along $C^1$ cone-curves; Borel–Cantelli, a flow box around $W^u(0)^+ \cap \operatorname{int}_\Sigma(N^+)$, and a compact projective-bundle saturation $\widehat{K}_N \subset K_N \times \mathbb{RP}^2$ yield both bounds on $\lambda_1(\mu)$ without invoking Pesin's entropy formula, Lasota–Yorke estimates, or stable-foliation regularity.

## Files

- `PROOF.md` — complete self-contained mathematical proof, how each computed check enters, and relation to earlier work.
- `verify.py` — end-to-end verification driver (compiles `verify_lorenz.cpp` into a temporary directory without modifying this folder, runs it from scratch, and runs `crosscheck.py`; ends with `VERIFIED` or `NOT VERIFIED`).
- `iv.hpp` — IEEE-754 binary64 `FE_UPWARD` interval arithmetic, multiplication-verified `iv_sqrt`, Taylor-series `iv_log`/`iv_exp`/`exp_up_safe`, 3x3 cofactor/inverse, and startup self-test.
- `lorenz_xw.hpp` — validated block-lower-triangular 6D $(x, w)$ order-16 Taylor–Lohner QR integrator, general affine-plane crossing (`finish_plane_crossing`), and `verify_saddle_tower` for Conditions (T1)–(T6).
- `verify_lorenz.cpp` — standalone C++17 verifier implementing Checks 0–5 (no cached-table loading path) and exporting the deterministic certificate and 1-step table for cross-checking.
- `crosscheck.py` — mandatory stdlib-only exact-`Fraction` verification of Condition (R), Condition (P), exact $[0, 1]^2$ leaf tiling of all regular cells, collapsed-graph consistency, and certificate metadata; plus optional 200-bit `python-flint` `arb` + 60-digit `mpmath.iv` saddle-tower check, independent 128-bit `arb` recomputation of selected stopping-time matrix rows, and 40-digit `mpmath` direct-ODE spot checks.
- `spec.txt` — exact IEEE-754 hex-float specification of $p_s(x)$, the saddle tower, $z$-grid, and $N^+$ ribbon (treated as untrusted input by `verify_lorenz.cpp`).
- `gen_spec.cpp` — non-rigorous helper that generated `spec.txt` (included for reproducibility; not part of the trusted verification path).
- `check_output.txt` — verbatim output of `verify.py` on the final files.
- `log.md` — dated UTC work log, including failed and discarded attempts.

## How to Run

Requirements: `g++` (C++17, IEEE-754 binary64, tested with GCC 15.2.0 on x86_64) and Python 3 (standard library suffices for all proof-critical checks; `python-flint` and `mpmath` enable the optional independent high-precision cross-checks).

```bash
python3 -I -B -O verify.py --threads 2
```

On 2 CPU cores (GCC 15.2.0, x86_64, Python 3.13 with `python-flint` and `mpmath`), the recorded run in `check_output.txt` completed in 17 min 20 s wall time (788.04 s in the C++ verifier, remainder in compilation and Python cross-checks) with 662,352 KB (~647 MiB) peak RSS; pass `--skip-optional` to run only the C++ verifier and mandatory stdlib exact-`Fraction` checks. The last line is `VERIFIED` (exit code 0).

## Sources

1. V. Araújo, M. J. Pacifico, E. R. Pujals, and M. Viana, *Singular-hyperbolic attractors are chaotic*, Trans. Amer. Math. Soc. 361 (2009), 2431–2485, https://arxiv.org/abs/math/0511352, DOI `10.1090/S0002-9947-08-04595-9`.
2. V. Araújo and I. Melbourne, *Exponential decay of correlations for nonuniformly hyperbolic flows with a $C^{1+\alpha}$ stable foliation, including the classical Lorenz attractor*, Ann. Henri Poincaré 17 (2016), 2975–3004, https://arxiv.org/abs/1504.04316, DOI `10.1007/s00023-016-0482-9`.
3. G. A. Leonov, N. V. Kuznetsov, N. A. Korzhemanova, and D. V. Kusakin, *The Lyapunov dimension formula for the global attractor of the Lorenz system*, https://arxiv.org/abs/1508.07498, DOI `10.1016/j.cnsns.2016.04.032` (cited only for the historical baseline).
4. W. Tucker, *A Rigorous ODE Solver and Smale's 14th Problem*, Found. Comput. Math. 2(1) (2002), 53–117, https://doi.org/10.1007/s002080010018 (article page and abstract read; theorem invoked as stated in [1] and [2]).
