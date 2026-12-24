# PC-1040: Four-Dimensional Gravitational Positivity Beyond Leading Soft Logarithms

## Result Summary

For $2 \to 2$ elastic scattering of identical massless shift-symmetric scalars coupled to $3+1$-dimensional Einstein gravity in unbounded Minkowski spacetime—with heavy threshold $M$, fixed soft-graviton energy resolution $\varepsilon$, Newton's constant $G$, scaling variables $g \equiv G M^2$, $L \equiv \log(M/\varepsilon)$, $\lambda \equiv G M^2 \log(M/\varepsilon) = g L$, and $\overline{\mathrm{MS}}$-renormalized local couplings $c_2(s^2+t^2+u^2) + c_3 stu$—this submission establishes four unconditional mathematical theorems (**Theorems 1–4**) and derives the conditional all-$\lambda$ next-to-leading-logarithmic (NLL) positivity bounds on $c_2$ and $c_3$ at order $O(G M^2)$ (**Theorem 5** and **Corollaries 5.1–5.3**) under explicit S-matrix hypotheses **H1–H5**:

1. **Exact $O(G M^2)$ soft-graviton mismatch and four obstructions (Theorem 1):** The regulator-independent mismatch between the crossing-symmetric Weinberg-stripped amplitude $\mathcal{M}_{\kappa\varepsilon}$ and the unitary CoM dressed amplitude $\mathcal{M}_{\mathrm{dr}}^\varepsilon$ is $\Delta K(s, y; \kappa) = \frac{G s}{\pi}[F(y) + (2\log\kappa) H_1(y)] - 2i G s \log\kappa + O((Gs)^2)$ (verified in both dimensional and massive-graviton regularization to $< 10^{-14}$ with certified tail enclosure, and against exact 4D CoM two-scalar unitarity cuts at $\kappa = 1$ with zero residual at $O(G c_2)$ and $O(G c_3)$). This implies: **(O1)** unique Coulomb-phase matching $\kappa = 1$ ($\hat{\mathcal{E}} = \varepsilon$); **(O2)** analytic unremovability of $F(y)$ and failure of partial-wave positivity of $\mathrm{Im}\,\mathcal{M}_\varepsilon$ ($f_4 = -0.004335402\ldots < 0$, $f_6 = -0.001802031\ldots < 0$, so pure $S$-wave scattering yields $\rho_4^{\mathrm{str}} < 0$); **(O3)** boundary-functional instability at the extremal tree slope $c_3 M^2 = 3 c_2$ ($I_2 = -2$), witnessed by `F2_bad` (fully tree-certified for all even $\ell \ge 0$, $\gamma_F(1) = -0.514146 < -1/2$, $\widetilde{P}_0(1; g) < 0$ for all $g \in (0, 10^{-5}]$); and **(O4)** trans-Planckian kernel failure for $s > S_* = M^2 e^{\eta/\sqrt{g}}$, witnessed by `F1_h60` ($\widetilde{P}_0(e^{-400000}; 10^{-9}) < -47$).
2. **Exact one-loop arcs, uniform-$q$ proof of $1/(4\pi^2)$, all-$\lambda$ resummation, and three verified literature discrepancies (Theorem 2):** Proves uniformly in $q \in (0, M/\sqrt{3}]$ via exact partial fractions that the box-plus-triangle arc satisfies $B_1 + B_2 = 16 V\log V + 16\log^2 V + c_0 + O((\log V)/V)$ with zero $V$ and zero $\log V$ coefficients, fixing the pure-GR $\lambda^2$ coefficient to $-16 C_\psi \lambda^2 = -\frac{1}{4\pi^2}(8\pi\lambda)^2 C_\psi$ and resolving three discrepancies **(D1)–(D3)** in Bellazzini et al. (JHEP 07 (2026) 235; arXiv:2512.13780v3). Derives the universal all-$\lambda$ resummation multiplier $E_\lambda(q)$ (first zero of $E_\lambda(0) = 1 - \frac{2}{\pi}\mathrm{Si}(2\lambda)$ at $\lambda_0 \in (0.9632, 0.9633)$) and $F_{\mathrm{LL}}(\lambda) = 8\pi\lambda + 16\sin^2\lambda - 16\lambda\,\mathrm{Si}(2\lambda)$.
3. **Finite IR-regulator removal via exact Weber three-way cancellation (Theorem 3):** Matching at $q_* = \varepsilon g^{-4}$, the deep-IR 1PM eikonal integral evaluates via Weber's formula (canceling both $2$ and $e^{-2i\gamma_E G s}$ from $b_0 = 2 e^{-\gamma_E}/\varepsilon$) and the exact identity $16 x(\frac{\pi}{2} - \mathrm{Si}(2x) + \frac{1-\cos(2x)}{2x}) \equiv F_{\mathrm{LL}}(x)$ to $+C_\psi F_{\mathrm{LL}}(g L_*) + O(g/\log^2(1/g))$, canceling the $q_*$-dependence against the perturbative arc with **zero $O(g)$ constant shift** and controlling 2PM graviton-loop errors without any UV Regge model.
4. **Certified all-spin $F$-perturbed kernel positivity and explicit NLL bounds (Theorems 4–5):** Certifies three exact-rational $(1-u)^4$ Bernstein functionals (`F1_h60`, `F2_opt`, `F4_h600`) across all even $\ell \ge 0$, all $x \in [e^{-\eta/\sqrt{g}}, 1]$, and all $g \in (0, g_0]$:

| Functional | Target bound (tree slope) | $C_\psi$ | $(\eta, g_0)$ | Leading + $O(g)$ pure-GR terms at small $\lambda$ | Certified $\ell \ge 0$ check |
| --- | --- | ---: | --- | --- | --- |
| `F1_h60` | $2 c_2 M^4 \ge \dots$ ($I_2 = 0$) | $84$ | $(1/2000,\, 10^{-9})$ | $+84(8\pi\lambda - 16\lambda^2) - 4797.153\,g + 6035.515\,g\lambda$ | $\mathrm{err}_A = 0.2947$, $\mathrm{err}_B = 0.2837 < 1/2$ |
| `F2_opt` | $2 c_2 M^4 - \frac{2}{3} c_3 M^6 \ge \dots$ ($c_3 M^2 \le 3 c_2$) | $627$ | $(1/10000,\, 10^{-10})$ | $+627(8\pi\lambda - 16\lambda^2) - 39751.463\,g + 50348.909\,g\lambda$ | $\mathrm{err}_A = 0.1878$, $\mathrm{err}_B = 0.2089 < 1/2$; $\min_{[0.99,1]}\gamma_F \ge 0.4280 > 1/3$ |
| `F4_h600` | $2 c_2 M^4 + \frac{11}{60} c_3 M^6 \ge \dots$ ($c_3 M^2 \ge -\frac{120}{11} c_2$) | $424.2$ | $(1/12000,\, 10^{-10})$ | $+424.2(8\pi\lambda - 16\lambda^2) - 32497.429\,g + 41295.851\,g\lambda$ | $\mathrm{err}_A = 0.1975$, $\mathrm{err}_B = 0.3448 < 1/2$ |

All one-loop $O(G c_2)$, $O(G c_3)$, and $O(c_2^2)$ smeared coefficients are RG-invariant and verified against heavy-scalar exchange ($c_2 M^4 = 1, c_3 M^6 = 3$: exact tree zero, $O(\lambda)$ shift $+1.8770268\,\lambda > 0$). Because nonperturbative proofs of crossing-symmetric fixed-$q^2$ analyticity/Regge boundedness (H1–H2) and trans-Planckian soft/tail control (H3–H4) remain open, the claim is classified honestly as a **partial result**.

## Files

- `proof.md` — Complete self-contained mathematical proof of Theorems 1–5, Corollaries 5.1–5.3, explicit Hypotheses H1–H5, and verified bibliography.
- `verify.py` — Standalone offline verification script (`fractions.Fraction`, `sympy`, `python-flint` `arb`/`acb`; zero user-level floats, zero `assert` statements, zero file/network I/O). Note: SymPy is used for exact rational/symbolic polynomial and series identities (while SymPy internals may use floating-point helpers outside certified gates, every proof-critical numerical inequality is verified strictly in `Fraction` or certified `python-flint` `arb`/`acb` ball arithmetic with explicit `analytic` branch-cut checks).
- `check_output.txt` — Exact deterministic stdout from clean-directory offline execution of `verify.py`.
- `log.md` — Chronological UTC research and verification log, including all exploratory tools, dead ends, and bugs fixed.
- `issue_draft.md` — Submission-ready Physics Commons issue draft.

## Reproduction

Requires Python 3 with `sympy` and `python-flint` installed (runs offline, single-threaded, `< 1.5 GB` RAM, ~2 minutes):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output matches `check_output.txt` byte-for-byte across `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` with distinct `PYTHONHASHSEED` values (`11` and `22`).

## Sources Used

All sources below were opened and verified directly:
- A. Adams et al., JHEP 10 (2006) 014 — https://doi.org/10.1088/1126-6708/2006/10/014 (arXiv:hep-th/0602178)
- J. Tokuda, K. Aoki, S. Hirano, JHEP 11 (2020) 054 — https://doi.org/10.1007/JHEP11(2020)054 (arXiv:2007.15009)
- S. Caron-Huot, D. Mazáč, L. Rastelli, D. Simmons-Duffin, JHEP 07 (2021) 110 — https://doi.org/10.1007/JHEP07(2021)110 (arXiv:2102.08951)
- T. Noumi, J. Tokuda, JHEP 06 (2023) 032 — https://doi.org/10.1007/JHEP06(2023)032 (arXiv:2212.08001)
- C.-H. Chang, J. Parra-Martinez, JHEP 08 (2025) 175 — https://doi.org/10.1007/JHEP08(2025)175 (arXiv:2501.17949)
- C. Beadle et al., JHEP 06 (2025) 209 — https://doi.org/10.1007/JHEP06(2025)209 (arXiv:2501.18465)
- L. Lippstreu, JHEP 12 (2026) 072 — https://doi.org/10.1007/JHEP12(2026)072 (arXiv:2505.04702)
- B. Bellazzini et al., JHEP 07 (2026) 235 — https://doi.org/10.1007/JHEP07(2026)235 and arXiv:2512.13780v3 (https://arxiv.org/abs/2512.13780)
- J. Fernandez, M. Ruhdorfer, J. Serra, JHEP 06 (2026) 259 — https://doi.org/10.1007/JHEP06(2026)259 (arXiv:2603.15755)
- Z. Dong, arXiv:2610.19149v2 (unrefereed preprint) — https://arxiv.org/abs/2610.19149
- Z. Dong, arXiv:2611.14721v1 (unrefereed preprint) — https://arxiv.org/abs/2611.14721
- Whetstone Math, hexagon:2612.04879v1 (unrefereed preprint) — https://hexagonmath.org/abs/2612.04879v1
