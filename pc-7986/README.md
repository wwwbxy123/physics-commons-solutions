# PC-7986: Finite-Matrix Origin of the Complex Liouville de Sitter Entropy

- **Problem:** PC-7986 (PC-007986) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-7986
- **Claim:** `partial result`
- **Official checking program:** None (expert verification; `verify.py` is a standalone offline companion script).

## Summary

For the complex Liouville string (CLS) spectral curve $x(z) = -2\cos(\pi b^{-1}\sqrt{z})$, $y(z) = 2\cos(\pi b\sqrt{z})$ with $b^2 = i\eta\sigma$ ($\eta \in \{+1, -1\}$, $\sigma > 0$) and $S_0 \in \mathbb{R}$, setting $z = i\eta\zeta$ yields a real entire curve $(x_{\mathrm{CLS}}(\zeta), y_{\mathrm{CLS}}(\zeta)) = (-2\cos(\pi\sqrt{\zeta/\sigma}), 2\cosh(\pi\sqrt{\sigma\zeta}))$. The main text `proof.md` proves six theorems:

1. **Theorem 1 (Obstructions):** Real-potential Hermitian integrals (and factorized contours in $[\mathbb{R}] \times [\mathbb{R}]$) cannot reproduce the CLS density across $(E_0, E_1)$; monotonic real-ray connection of both physical-sheet poles forces $\gamma_1 \gamma_2 < 0$ (whereas $\mathcal{H}_N \times \mathcal{H}_N$ has $h_n / h_{n-1} > 0$); terminating the cut at $E_0 = 2\cosh(\pi/\sigma)$ onto an empty contour creates a logarithmic singularity incompatible with the CLS curve.
2. **Theorem 2 (Global S-curve geometry):** The positive-density S-curve leaves $[2, E_0]$ uniquely and orthogonally at $E_0$ into two complex-conjugate, globally simple proper logarithmic spirals $\Gamma_{\mathrm{CLS}}^\pm$ (with $v \mp \sigma u \to \mp(\frac{\pi}{2} + \arctan\sigma)$), each defining a biholomorphic deformed physical sheet $\mathcal{S}_x^\pm$. The two spirals cross on $\mathbb{R}$ infinitely often, no nontrivial convex split $\lambda \in (0, 1)$ gives a CLS branch, and the two-matrix effective potential at $(1, 1)$ has $\det\operatorname{Hess}_{x,y} V_{\mathrm{eff}} = -2$ with an entangled local Lefschetz thimble.
3. **Theorem 3 (Opposite-sign Chebyshev approximants):** For every $K \ge 3$ and $\sigma > 0$, $(x_K, y_K) = (-2 T_K(1 - \frac{\pi^2\zeta}{2\sigma K^2}), 2 T_K(1 + \frac{\pi^2\sigma\zeta}{2K^2}))$ obeys an explicit global $O(K^{-2})$ error bound, has $K - 1$ simple positive $x$-branch points, and has precisely $\frac{1}{2}(K-1)(K-2)$ transverse complex-conjugate nodes ($r, s \ge 1$, $r + s \le K - 1$) with purely imaginary periods (no spurious nodes or cusps).
4. **Theorem 4 (Explicit finite-$N$ two-matrix family):** For odd $K \ge 3$ ($d = K + 2$), we construct explicit real, even-degree ($d + 1 = K + 3$), strictly confining polynomial potentials $V_{1,K,\varepsilon}, V_{2,K,\varepsilon}$ satisfying the exact irreducible planar master loop equation $P_0(X, Y) = 0$, with all $d + 1$ zeros of $X'$ and $Y'$ simple and regular, a $d^2$-dimensional space of absolutely convergent contours with linearly independent moment functionals (including explicit non-real S-curve-departure contours $\Gamma_{1,N}^\pm \times \Gamma_{2,N}^\pm$), $Z_N \neq 0$ on a Zariski-open dense set of weights, exact finite-$N$ master loop equations on factorized normal-matrix contours, and the single-sequence scaling $K_N = 2\lfloor (\log N)^{1/6}\rfloor + 3$, $\varepsilon_N = (e^{S_0}/N)^{1/(2K_N+2)}$, $a_N = b_N = (e^{S_0}/N)^{1/2}$.
5. **Theorem 5 (Double-scaling convergence):** As $N \to \infty$, the rescaled curve, branch points, nodal points, purely imaginary tensions $T_{r,s}^{(N)}$, one-loop prefactors $\mathcal{B}_{r,s}^{(N)}$, cross-ratios $C_{r,s;r',s'}^{(N)}$, and all-genus topological recursion differentials $N^{2-2g-n}\omega_{g,n}^{(N)}$ (for both $M_1$ and $M_2$, all $2g - 2 + n > 0$) converge locally uniformly to their CLS values.
6. **Theorem 6 (Entropy count and doubly non-perturbative corrections):** At finite $N$, the first zeros of $\rho_{0,N}^{(1)}$ and $\rho_{0,N}^{(2)}$, the $(1, 1)$ node, the saddle of $V_{\mathrm{eff},N}$, and the orthogonal S-curve departure coincide; the planar counts agree identically and equal $N_{\mathrm{eff}} + e^{S_0}\kappa_2(\sigma) K_N^{-2} + O_{\sigma,S_0}(K_N^{-4}) \to N_{\mathrm{eff}}$. All genus-$g$ keyhole counts converge, and $N_1(\sigma) - N_1(\sigma^{-1})$ is evaluated in closed form (strictly nonzero for all $\sigma \neq 1$), giving $N_0 N_1(\sigma) \to -\frac{4+\pi^2}{48\pi^4}$ and $N_0 N_1(\sigma^{-1}) \to -\frac{2+\pi^2}{48\pi^4}$ as $\sigma \to 0^+$. Doubly non-perturbative corrections to $2\log N_{\mathrm{eff}}$ are not uniquely fixed by the spectral curve, potentials, convergence, or S-curve departure (proved unconditionally at finite $N$, for integer filling fractions, saddle-width shifts, and joint-limit phases, and conditionally on the one-instanton trans-series of arXiv:2410.09179v2 Eq. (4.7), where reality-preserving $(r, 1)$ sectors give linearly independent $O(N_{\mathrm{eff}}^{-3/2})$ oscillations).

**Open gap (why `partial result`):** We do not prove by $(d_N + 1) \times (d_N + 1)$ Riemann–Hilbert / nonlinear steepest-descent analysis that the convergent finite-$N$ integral $Z_N(\Gamma_N)$ on a specific chosen non-real contour is nonzero for every $N$ and concentrates asymptotically on the genus-$0$ saddle $(X_N, Y_N)$ (with asymptotic expansion $\omega_{g,n}^{(N)}$, biorthogonal kernel converging to the CLS density and trans-series, and the local scaling kernel resolving the logarithmic $(1, 1)$ singularity at $E_0$). See Section 8 of `proof.md`.

## Files

- `proof.md` — complete statements, proofs, certified numerical tables, open gaps, and references.
- `verify.py` — standalone offline verification script (no network or filesystem access, zero `assert` statements, zero user-level float literals; uses exact `int`/`fractions.Fraction`, `sympy` symbolic algebra without explicit `evalf`/`N` calls—noting that `sympy` internals may invoke numeric heuristics internally, so we do not claim zero internal floats—and certified `python-flint` `arb`/`acb` ball arithmetic).
- `check_output.txt` — exact stdout from running `verify.py` in a clean directory (verified byte-identical across four isolated/optimized/hash-seeded replays).
- `log.md` — UTC-timestamped work log of prior-art checks, abandoned approaches, proof development, and verification.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders for submission metadata and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested on 3.13.18), `sympy` 1.14.0, and `python-flint` 0.9.0. Run from a clean directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (also verified under `-W error -I -B -O` and under `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`).

## Sources

Full bibliographic details and access disclosures are in the References section of `proof.md`:
- arXiv:2609.19454v1 ( https://arxiv.org/abs/2609.19454 )
- arXiv:2501.01486v1, SciPost Phys. 18, 131 (2025), DOI 10.21468/SciPostPhys.18.4.131 ( https://arxiv.org/abs/2501.01486 )
- arXiv:2410.07345v2, SciPost Phys. 18, 154 (2025), DOI 10.21468/SciPostPhys.18.5.154 ( https://arxiv.org/abs/2410.07345 )
- arXiv:2410.09179v2, SciPost Phys. 19, 034 (2025), DOI 10.21468/SciPostPhys.19.2.034 ( https://arxiv.org/abs/2410.09179 )
- arXiv:hep-th/0210047v1, JHEP 01 (2003) 051, DOI 10.1088/1126-6708/2003/01/051 ( https://arxiv.org/abs/hep-th/0210047 )
- arXiv:math-ph/0603003v2, JHEP 12 (2006) 053, DOI 10.1088/1126-6708/2006/12/053 ( https://arxiv.org/abs/math-ph/0603003 )
- arXiv:nlin/0108049v3, Commun. Math. Phys. 229, 73–120 (2002), DOI 10.1007/s002200200663 ( https://arxiv.org/abs/nlin/0108049 )
- arXiv:2609.00517v2, abstract only, unrefereed context ( https://arxiv.org/abs/2609.00517 )
