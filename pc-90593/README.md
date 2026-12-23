# PC-90593: Explicit Rigorous Lower Bound on the Largest Lyapunov Exponent of the Classical Lorenz Attractor

## Result

For the classical Lorenz system $\dot{x} = 10(y - x)$, $\dot{y} = 28x - y - xz$, $\dot{z} = xy - \frac{8}{3}z$, let $\Lambda$ be the classical Lorenz attractor and $\mu$ its unique physical (SRB) measure. We prove:

- **Theorem 1.1 (partial milestone of PC-90593):** $\lambda_1(\mu) \ge \frac{147}{200} = 0.735$. Combined with the known upper bound $\lambda_1(\mu) \le \frac{\sqrt{1201}-11}{2} - \frac{8}{3} < \frac{55}{6}$, this gives $\frac{147}{200} \le \lambda_1(\mu) \le \frac{55}{6}$.
- **Theorem 1.2:** $\lambda_1(\nu) \ge \frac{147}{200}$ for every ergodic $\Phi_t$-invariant Borel probability measure $\nu$ with $\operatorname{supp}(\nu) \subseteq \Lambda$.

This addresses the **partial milestone** of PC-90593 (previously only the qualitative bound $\lambda_1 > 0$ was known, with no explicit positive lower bound). The full target (width $b - a \le 0.1$) remains open in this package. (Numerically, $\lambda_1(\mu) \approx 0.9056$, while the smallest periodic-orbit exponent found in our exploration is $\approx 0.7554$.)

## Method

We evolve the exterior-square cocycle $w(t) = (D\Phi_t(p)\xi) \times f(\Phi_t(p)) = \operatorname{cof}(D\Phi_t(p)) w(0)$, which avoids differentiating the singular Poincaré map and has a single positive eigenvalue ($\approx 9.161$) and two strongly negative eigenvalues ($-11$ and $\approx -25.494$) at the origin. Around the origin we construct a single analytic, cubic-centered saddle tower $\mathcal{T}$ ($z \in [-2^{-12}, 10]$, $|u| \le 1/2$, $|s - q(z)u| \le 2^{-7}$) without any normal-form transformation, sliced into 240 monotone-$z$ upper slabs and 10 bottom exit slices. On $\Sigma = \{z = 27\}$, using the symmetry $S(x,y,z) = (-x,-y,z)$, we cover one wing by a compact ribbon $N^+$ of $2901$ strictly convex, approximately stable-aligned quadrilaterals, and verify first-return forward invariance into $\operatorname{int}_\Sigma(N^+ \cup S(N^+))$, $W^u(0)$ entry into $\operatorname{int}_\Sigma(N)$, and $w$-cone invariance using a standalone C++17 order-16 Taylor–Lohner QR $C^0 + C^1$ integrator in IEEE-754 binary64 `FE_UPWARD` interval arithmetic (with no `libm` `log`/`exp`/`pow`/`fma`). Finally, a potential function $h$ on the 3152-vertex, 70,360-edge transition graph certifies $\lambda_1 \ge 147/200$, and is independently re-checked in exact rational arithmetic (`fractions.Fraction`).

## Files

- `PROOF.md` — complete mathematical proof, how each computed check enters, and relation to earlier work.
- `verify.py` — end-to-end verification driver (compiles `verify_lorenz.cpp` into a temporary directory without modifying this folder, runs it, and runs `crosscheck.py`; ends with `VERIFIED` or `NOT VERIFIED`).
- `iv.hpp` — IEEE-754 binary64 `FE_UPWARD` interval arithmetic, multiplication-verified `iv_sqrt`, Taylor-series `iv_log`/`iv_exp`, 3x3 cofactor/inverse, and startup self-test.
- `lorenz_ode.hpp` — validated order-16 $C^0 + C^1$ Taylor–Lohner QR integrator, projective `WCone` propagator, downward Poincaré crossing, and `verify_saddle_tower`.
- `verify_lorenz.cpp` — standalone C++17 verifier implementing Checks 0–4 and dumping the edge/potential certificate.
- `crosscheck.py` — independent exact-`Fraction` check of ribbon geometry and all 70,360 potential inequalities (stdlib only), plus optional 200-bit `python-flint` `arb` + 60-digit `mpmath.iv` saddle-tower verification and 40-digit `mpmath` direct-ODE spot checks.
- `spec.txt` — exact IEEE-754 hex-float specification of the saddle tower, $z$-grid, and $N^+$ ribbon (treated as untrusted input by `verify_lorenz.cpp`).
- `gen_spec.cpp` — non-rigorous helper that generated `spec.txt` (included for reproducibility; not part of the trusted verification path).
- `check_output.txt` — verbatim output of `verify.py` on the final files.
- `sampling_test.py`, `sampling_output.txt` — independent test, not part of the proof (numpy): 72000 random points and directions are followed with a plain Runge–Kutta integrator; landing cell, cone and growth are compared with the certificate `cert.txt` written by `verify.py`.
- `log.md` — dated UTC work log, including failed/discarded attempts.

## How to Run

Requirements: `g++` (C++17, IEEE-754 binary64, tested with GCC 15.2.0 on x86_64) and Python 3 (standard library suffices for all proof-critical checks; `python-flint` and `mpmath` enable the extra independent high-precision cross-checks).

```bash
python3 -B -O verify.py --threads 2
```

Expected runtime: about 2 minutes on 2 CPU cores (well under 200 MB RAM). The last line is `VERIFIED` (exit code 0).

## Sources

1. V. Araújo, M. J. Pacifico, E. R. Pujals, and M. Viana, *Singular-hyperbolic attractors are chaotic*, Trans. Amer. Math. Soc. 361 (2009), 2431–2485, https://arxiv.org/abs/math/0511352, DOI `10.1090/S0002-9947-08-04595-9`.
2. V. Araújo and I. Melbourne, *Exponential decay of correlations for nonuniformly hyperbolic flows with a $C^{1+\alpha}$ stable foliation, including the classical Lorenz attractor*, Ann. Henri Poincaré 17 (2016), 2975–3004, https://arxiv.org/abs/1504.04316, DOI `10.1007/s00023-016-0482-9`.
3. G. A. Leonov, N. V. Kuznetsov, N. A. Korzhemanova, and D. V. Kusakin, *The Lyapunov dimension formula for the global attractor of the Lorenz system*, https://arxiv.org/abs/1508.07498, DOI `10.1016/j.cnsns.2016.04.032`.
4. W. Tucker, *A Rigorous ODE Solver and Smale's 14th Problem*, Found. Comput. Math. 2(1) (2002), 53–117, https://doi.org/10.1007/s002080010018 (article page and abstract read; theorem invoked as stated in [1] and [2]).
