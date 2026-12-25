# PC-90829 Partial Result: Uniform Power-Saving Diffraction Bounds, $k = 0$ Discrepancy, and Spectral Gap for Horosphere Slices of $\{3,5,3\}$

## Result Summary

For the planar edge-intersection pattern $P_\Sigma = \iota_\Sigma(\Sigma \cap \mathcal{E}) \subset \mathbb{R}^2$ obtained by slicing the regular hyperbolic icosahedral honeycomb $\{3,5,3\}$ in $\mathbb{H}^3$ with any horosphere $\Sigma$, with counting function $N_\Sigma(R) = \#(P_\Sigma \cap \overline{B_R(0)})$, diffraction amplitude $A_\Sigma(R, k) = \sum_{p \in P_\Sigma, |p| \le R} e^{-i k \cdot p}$, and intensity $I_\Sigma(R, k) = |A_\Sigma(R, k)|^2 / N_\Sigma(R)$:

1. **Spectral gap and temperedness (Theorem 1):** The index-$2$ orientation-preserving Coxeter group $\Gamma^+ = [3,5,3]^+ \subset \mathrm{PSL}(2,\mathbb{C})$ satisfies $\lambda_1(\Gamma^+ \backslash \mathbb{H}^3) \ge \frac{128(21 - 8\sqrt{5})\pi^2}{605} > 6.497 > 1$ (and $> 6.499$ with the exact affine norm). Hence $L^2_0(\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C}))$ has no complementary series subrepresentations: every nontrivial irreducible subrepresentation is tempered unitary principal series.
2. **Quantitative $k = 0$ counting discrepancy and variance (Theorem 2):** With certified edge length $\ell = 2\operatorname{arccosh}((\sqrt{3}+\sqrt{15})/4) \approx 1.7365960799$, icosahedron volume $V_{\mathrm{ico}} = 120 V_T \approx 4.6860342738$, and density $\rho = 5\ell / V_{\mathrm{ico}} \approx 1.8529485472$:
   - $|N_\Sigma(R) - \rho\pi R^2| \le C R^{5/3}(\log R)^{2/3}$ uniformly for **every** horosphere $\Sigma$;
   - $\int_X |N_{\Sigma_x}(R) - \rho\pi R^2|^2\,d\mu(x) \le C R^{8/3}(\log R)^2$;
   - $|N_\Sigma(R) - \rho\pi R^2| = O_{\Sigma,\varepsilon}(R^{14/9 + \varepsilon})$ for almost every horosphere $\Sigma$.
3. **Uniform smooth twisted horospherical bounds on $\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C})$ (Theorem 3):** For every $f \in C^\infty(\Gamma^+ \backslash \mathrm{PSL}(2,\mathbb{C}))$ of zero mean and every compact $K \subset \mathbb{R}^2 \setminus \{0\}$, $|\int_{|w|\le R} e^{-ik\cdot w} f(x n_w)\,dw| \le C_{f,K} R^{17/9}(\log R)^{2/9}$ in one step, bootstrapping to $O_{f,K,\eta}(R^{2-\eta})$ for every $\eta < \frac{9-\sqrt{61}}{10} \approx 0.118975$.
4. **Uniform power-saving diffraction bounds for the discontinuous set $P_\Sigma$ (Theorem 4):** For every compact $K \subset \mathbb{R}^2 \setminus \{0\}$, uniformly over **every** horosphere $\Sigma \subset \mathbb{H}^3$ and every $k \in K$:
   - One step: $|A_\Sigma(R, k)| \le C_{K,1} R^{19/10}(\log R)^{1/5}$ and (for $R \ge R_0$, or whenever $N_\Sigma(R) > 0$) $I_\Sigma(R, k) \le C'_{K,1} R^{9/5}(\log R)^{2/5}$.
   - Multi-scale bootstrap ($\eta_0 = p_0 = 0$, $\eta_{m+1} = 4/(40 - 25\eta_m)$, $p_{m+1} = \eta_{m+1}(2 + 5 p_m)$): $|A_\Sigma(R, k)| \le C_{K,m} R^{2-\eta_m}(\log R)^{p_m}$ (giving $R^{142/75}(\log R)^{8/25}$ at $m=2$ and $R^{53/28}(\log R)^{27/70}$ at $m=3$), and therefore $\sup_\Sigma \sup_{k \in K} |A_\Sigma(R, k)| \le C_{K,\delta} R^{2-\delta}$ and (for $R \ge R_0$ or $N_\Sigma(R) > 0$) $\sup_\Sigma \sup_{k \in K} I_\Sigma(R, k) \le C'_{K,\delta} R^{2-2\delta}$ for every $\delta < \frac{4 - 2\sqrt{3}}{5} \approx 0.107180$ (intensity exponent $< 1.786$, versus $2$ for Bragg peaks).
5. **Fixed-$k$ mean-square bound (Proposition 5):** $\sup_{k \in K} \int_X |A_{\Sigma_x}(R, k)|^2\,d\mu(x) \le C_K R^{8/3}(\log R)^2$.

**Status:** Partial result strictly improving the best known rigorous results in PC-90829. The full Task ($R^{1+\varepsilon}$ for all $\Sigma$) and Milestone ($R^{1+\varepsilon}$ for almost every $\Sigma$) remain open.

## Method

1. **Elementary spectral gap:** Reflection across the four faces of the fundamental Coxeter orthoscheme $T_{3,5,3}$ splits $L^2(\Gamma^+ \backslash \mathbb{H}^3)$ into Neumann and Dirichlet problems on $T_{3,5,3}$. In Beltrami–Klein coordinates centered at the midpoint of the longest edge, $\sqrt{\det g_K}\, g_K^{-1} \succeq I_3$ and $T_{3,5,3}$ pulls back affinely from the cube orthoscheme $\Delta_{\mathrm{cube}} = \{0 \le x_1 \le x_2 \le x_3 \le 1\}$, reducing $\lambda_1 > 6.497 > 1$ to Fourier Parseval on $(\mathbb{R}/2\mathbb{Z})^3$ plus three exact integer Sylvester inequalities over $\mathbb{Q}(\sqrt{5})$.
2. **Self-contained tempered representation bounds:** Using the compact and Fourier (Kirillov) realizations of $\mathcal{P}^{(2m, i\nu)}$, we prove a log-sharp $W_K^1$ matrix-coefficient bound (with $\frac{T}{\sinh T}$ and exact $K$-type telescoping) and a $1$D/$2$D Kirillov $L^2$ bound for twisted convolutions that uses only first-order $H$-derivatives on $M$-invariant functions.
3. **Anisotropic Bruhat thickening and exact geometric cutoff:** Because $\bar{N}$ is contracted by $a_T$, thickening in Bruhat coordinates $N \bar{N} A M$ keeps $\tau_{\bar{N}} = \delta_0$ fixed of order $1$ while shrinking only $\tau_A, \tau_M$. Combining this with $K$-smoothed geometric envelopes gives Theorem 2 directly; combining it with van der Corput differencing, integration by parts in $N$, exact $C^\infty$ vertex/tangency cutoffs $F_\epsilon$, and multi-scale bootstrapping gives Theorems 3 and 4.

## Files

- `PROOF.md`: Complete mathematical proof (statements, lemmas, proofs, computation map, structural obstructions, and relation to earlier work).
- `verify.py`: Exact algebraic (`int`, `fractions.Fraction`, `sympy`) and certified ball-arithmetic (`python-flint` `arb`, `fmpq`) verifier; zero floating-point arithmetic, zero `assert` statements.
- `check_output.txt`: Exact output of running `verify.py`.
- `README.md`: This summary.
- `log.md`: Chronological UTC work log including intermediate calculations and dead ends.

## How to Run

Requires Python 3 with `sympy` and `python-flint`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -O verify.py
```

Both runs take roughly 10 seconds on 1 CPU core, produce output matching `check_output.txt`, and end with `VERIFIED` (exit code 0). Passing any command-line argument exits with code 2.

## Sources

1. N. Cheng, K. Sun, and X. Mao, *Phys. Rev. E* **110**, 054132 (2024), arXiv:2306.00871.
2. A. Venkatesh, *Ann. of Math.* **172**, 989–1094 (2010), arXiv:math/0506224.
3. S. C. Edwards, *J. Mod. Dyn.* **11**, 155–188 (2017), arXiv:1512.02373.
4. L. Flaminio, G. Forni, and J. Tanis, *Geom. Funct. Anal.* **26**, 1359–1448 (2016), arXiv:1507.05147.
5. J. Tanis and P. Vishe, *Int. Math. Res. Not.* **2015**, 13728–13756 (2015), arXiv:1501.05228.
6. A. Katz, *J. Anal. Math.* **150**, 1–35 (2023), arXiv:1910.04675.
7. R. Kellerhals, *Math. Ann.* **285**, 541–569 (1989).
8. A. W. Knapp, *Representation Theory of Semisimple Groups*, Princeton University Press (1986), Theorem 16.2.

Prepared with the assistance of an AI agent; all symbolic and interval-arithmetic claims are independently certified by `verify.py`.
