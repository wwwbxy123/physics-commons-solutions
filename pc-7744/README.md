# PC-7744: Ultraviolet completion with a nonzero cubic Lovelock graviton contact

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-7744 (ID: `PC-007744`, `verification: expert`, no official checking program, no milestones).

## Result Summary

We answer the tree-level four-graviton construction question of PC-7744 affirmatively in dimensions $D \in \{7, 8, 9, 10\}$ for every nonzero real cubic Lovelock contact coupling $\alpha_4'$ (both signs), and in dimension $D = 11$ for every $\alpha_4' > 0$ (in the amplitude convention $\mathcal{M}^{(1)}(0,0) = 8\pi G \alpha_4'$ of Caron-Huot et al., arXiv:2205.01495v1 Eq. (D4), equivalently $\alpha_4' = 24 \lambda_3$ for the MTW cubic Lovelock term $\frac{\lambda_3}{16\pi G}\sqrt{-g}\,\mathcal{E}_6$).

We construct two explicit, tachyon-free, parity-even, $S_4$-crossing-symmetric, gauge-invariant meromorphic families with pure Einstein–Hilbert massless sector ($\alpha_2 = \alpha_4 = 0$, no massless dilaton or two-form), simple poles only at $s, t, u \in M^2 \mathbb{Z}_{\ge 0}$ (no simultaneous poles), finite-spin unitary $\mathrm{SO}(D-1)$ factorization ($m_1 \le 2n + 2$) at every massive level $n \ge 1$, and strict $o(|s|^2)$ Regge boundedness at every fixed $t < 0$ in the complex $s$-plane away from the real poles:

- **Family I (single-scale, $D = 7, 8, 9, 10, 11$):** $\mathcal{M}_{\mathrm{I}} = 8\pi G[\mathcal{R}^4 V_M(s,t,u) + c M^2 \mathcal{G} F_M(s,t,u)]$, where $V_M$ is the Type II Virasoro–Shapiro scalar factor and $F_M = V_M - (stu)^{-1}$. Tree-level unitary at all levels if and only if $c \in [c_-(D), c_+(D)]$, with $\alpha_4' M^4 = 2\zeta(3) c$, fixed-$t$ Regge bound $O(|s|^{2 + 2t/M^2}) + O(1)$, and $O(1)$ Lovelock shift.
- **Family II (two-scale, exponentially soft, $D = 7, 8, 9, 10$):** $\mathcal{M}_{\mathrm{II}} = 8\pi G[(1-\lambda)(\mathcal{R}^4 + c_1 M^2 \mathcal{G}) V_M + \lambda(\mathcal{R}^4 + c_2 M^2 \mathcal{G}) V_{\sqrt{k}M}]$ for integer $k \ge 2$, $\lambda \in (0, 1)$, $c_1 \in [c_-(D), c_+(D)]$, $c_2 \in [k c_-(D), k c_+(D)]$, and $(1-\lambda)c_1 = -\lambda c_2 =: \kappa_0$. Gives $\alpha_4' M^4 = 2\zeta(3)(1 - k^{-3})\kappa_0$ (covering the full open interval $(2\zeta(3)c_-(D), 2\zeta(3)c_+(D))$ over $k \ge 2$), linearly falling Regge behavior $O(|s|^{2 + 2t/(kM^2)})$ for all $t < 0$, and exponential Gross–Mende decay $O(|s|\exp(-2 h(\xi)\operatorname{Re}(s)/(kM^2)))$ at physical fixed angle $t = -\xi s$ ($\xi \in (0,1)$).

| $D$ | Exact $c$ interval (Family I) | $\alpha_4' M^4$ (Family I) | Certified lower / upper enclosures |
|---:|---|---|---|
| $7$ | $[-4,\, 20/3]$ | $[-8\zeta(3),\, \frac{40}{3}\zeta(3)]$ | $[-9.616456, -9.616455]$ / $[16.027425, 16.027426]$ |
| $8$ | $[-36/11,\, 8/3]$ | $[-\frac{72}{11}\zeta(3),\, \frac{16}{3}\zeta(3)]$ | $[-7.868009, -7.868008]$ / $[6.410970, 6.410971]$ |
| $9$ | $[-49/36,\, 21/20]$ | $[-\frac{49}{18}\zeta(3),\, \frac{21}{10}\zeta(3)]$ | $[-3.272267, -3.272266]$ / $[2.524319, 2.524320]$ |
| $10$ | $[-32/65,\, 32/55]$ | $[-\frac{64}{65}\zeta(3),\, \frac{64}{55}\zeta(3)]$ | $[-1.183564, -1.183563]$ / $[1.398757, 1.398758]$ |
| $11$ | $[0,\, 3/7]$ | $[0,\, \frac{6}{7}\zeta(3)]$ | $[0.000000, 0.000000]$ / $[1.030334, 1.030335]$ |

Choosing $M > 0$ sufficiently small realizes any nonzero $\alpha_4' \in \mathbb{R}$ for $D \in \{7, 8, 9, 10\}$ and any $\alpha_4' > 0$ for $D = 11$. For Family I, the $s = M^2$ residue also restricts $c \in [20/63, 5/13]$ in $D = 12$ and admits no real $c$ in $D \ge 13$.

**Claim and limits.** This package presents a `full solution` to the existential tree-level four-graviton construction question (covering both $D = 7$ and the generic $D \ge 8$ triple-copy regime $D = 8, 9, 10, 11$). It leaves open $D \ge 12$, $D = 11$ with $\alpha_4' < 0$ (or exponential fixed-angle softness in $D = 11$), higher-multiplicity ($N \ge 5$) tree-level factorization, loop-level/nonperturbative unitarity, and an underlying full quantum gravity theory; if the problem is interpreted universally over all $D \ge 7$ or as requiring all-multiplicity/loop completion, it should be classified as a `partial result`.

## Method

1. **Low-energy match:** Exact all-$D$ Cauchy–Binet proof that the cubic Lovelock density $\mathcal{E}_6$ yields $3\mathcal{G}$ at four points (with zero off-shell two- and three-point vertices), giving $\alpha_4' = 24\lambda_3$, and exact massless $s = 0$ factorization of $\mathcal{M}_{\mathrm{EH}}$ over the $\mathrm{SO}(D-2)$ graviton.
2. **Analyticity and Regge bounds:** Sequential holomorphic division of $H - 1$ by $s, t, u$, absence of simultaneous poles, Euler reflection and Stirling bounds in the full complex $s$-plane away from real poles, convergence of all Regge-spin $k_{\mathrm{R}} \ge 2$ dispersive sum rules on expanding circles, and smeared $\mathcal{M}_\Psi(s)/s^2 \to 0$.
3. **Exact $\mathrm{O}(d)$ decomposition ($d = D - 1$):** Canonical anticommutation relation (CAR) $\mathfrak{sl}_2$ and Casimir operators decompose $\mathcal{R}^4 + \tilde c s \mathcal{G}$ into orthogonal real $\mathrm{O}(d)$ channels ($[0], [2], [2,2], [2,2,2], [4], [1,1,1]$, and $W_{\mathrm{odd}}$), valid on all non-factorized TT graviton tensors by null-vector spanning. Necessity follows from $\mathrm{O}(d)$ Schur orthogonality and distinct Casimir eigenvalues.
4. **Self-contained all-level Gegenbauer positivity:** Adapting the Bessel-recurrence and first-exit method of Chen and Yin (arXiv:2608.25183v1) without invoking any external positivity theorem, we prove $B_{n,j}^8 > 0$ (19-term polynomial), $B_{n,j}^{10} \ge 0$ (single 182-term polynomial, zero only at $(3,0)$), and the exact sign classification of $B_{n,j}^{11}$ (zeros $(4,1), (8,1)$; six negatives $(3,0), (5,0), (6,1), (7,0), (9,0), (11,0)$). Direct exact rational expansion shows $(R_n^{\mathrm{I}})^2$ has strictly positive even-$J$ coefficients in $C_J^{(4)}$ at all six exceptional levels, and isometric restriction $S^{d-1} \hookrightarrow S^9$ yields $C_{n,J}^{(D)} \ge 0$ for all $4 \le D \le 11$ and all $n \ge 1$.

## Files

- `proof.md` — Complete, self-contained proof, including Appendix A with all exact certificate polynomials in full.
- `verify.py` — Standalone, offline, exact-arithmetic verifier (Python 3.10+ stdlib `__future__`, `fractions`, `itertools`, plus `sympy`; zero user-level floating-point arithmetic — `sympy` runs only internal constant-only `evalf` calls with 0 free symbols and 0 finite `Float` constructions — zero randomness, zero network access).
- `check_output.txt` — Exact captured stdout of `verify.py` (61 lines, ending with `ALL CHECKS PASSED (9424 exact checks).`).
- `log.md` — Timestamped (UTC) research, prior-art, and verification log.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (not posted).

## Reproduction

Requires Python 3.10+ and `sympy` (tested with Python 3.13.18 and `sympy` 1.14.0; single-core runtime ~10 s, peak RSS ~76 MB). From a clean directory containing `verify.py`:

```sh
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands exit with status `0`, empty stderr, and stdout byte-identical to `check_output.txt` (modulo the printed `sympy` version string if a different `sympy` release is used).

## Sources

1. J. J. M. Carrasco, S. S. Chava, A. Edison, E. Kloster, and S. Zekioğlu, Phys. Rev. D 113, 125008 (2026), https://arxiv.org/abs/2601.09815 (v2), https://doi.org/10.1103/fxbh-9sgd
2. S. Caron-Huot, Y.-Z. Li, J. Parra-Martinez, and D. Simmons-Duffin, Phys. Rev. D 108, 026007 (2023), https://arxiv.org/abs/2205.01495 (v1), https://doi.org/10.1103/PhysRevD.108.026007
3. S. Dutta Chowdhury, A. Gadde, T. Gopalka, I. Halder, L. Janagal, and S. Minwalla, JHEP 02 (2020) 114, https://arxiv.org/abs/1910.14392 (v2), https://doi.org/10.1007/JHEP02(2020)114
4. N. Arkani-Hamed, L. Eberhardt, Y.-t. Huang, and S. Mizera, JHEP 02 (2022) 197, https://arxiv.org/abs/2201.11575 (v1), https://doi.org/10.1007/JHEP02(2022)197
5. G. Mansfield, JHEP 07 (2025) 179, https://arxiv.org/abs/2502.20372 (v2), https://doi.org/10.1007/JHEP07(2025)179 (context only).
6. Q. Chen and Y. Yin, https://arxiv.org/abs/2608.25183 (v1, unrefereed preprint; method inspiration only, not invoked as a theorem).
7. K. Häring and A. Zhiboedov, SciPost Phys. 16, 034 (2024), https://arxiv.org/abs/2202.08280 (v2), https://doi.org/10.21468/SciPostPhys.16.1.034 (context only).
