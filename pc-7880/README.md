# PC-7880: Dirac Spectral Gap Above the Two-Flavor QCD Chiral Transition

- **Problem:** PC-7880 (`PC-007880`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-7880
- **Claim:** `partial result` (no official milestones; `verification: expert`; no checking program for this problem)
- **Status of the continuum problem:** **Open.** None of the results here proves or disproves a Dirac spectral gap in continuum three-color two-flavor QCD, because the lattice lower bounds are not uniform as the lattice spacing $a \to 0$ and the continuum/semiclassical results are deterministic, one-loop perturbative, truncated-model, or conditional statements.

## Summary of Results

All proofs are self-contained in `proof.md` and take the thermodynamic limit $V \to \infty$ before $m \to 0^+$, excluding exact zero modes ($\lambda = 0$).

1. **Finite-spacing ($a > 0$) lattice no-gap theorems, unsmeared links (Theorems 3.1 and 3.4):** For compact $SU(3)$ thermal lattice QCD on $\mathbb{Z}_{N_t} \times \mathbb{Z}_L^3$ at fixed $a > 0$ and any measurable gauge action with finite single-link oscillation $C_g < \infty$ (including Wilson and plaquette-plus-$1\times 2$-rectangle actions at all finite $\beta_g$), we prove strictly positive lower bounds on $\mu_0([\lambda_1, \lambda_2])$ and hence $\lambda_g = 0$ for:
   - staggered fermions (even $N_t \ge 2$, even $L$, all $r \ge 0$, including rooted $N_f = 2$ at $r = 1/2$, with the standard rooting caveat) and naive fermions (all $N_t \ge 2$, all $r \ge 0$);
   - unrooted, doubler-free, finite-even-$L_s$ 4D effective domain-wall / polar-overlap fermions (all $N_t \ge 2$, $M_0 = 1$, $\alpha > 0$, all $r \ge 0$ including $r = 2$ for $N_f = 2$, $am \in (0, 1)$, measuring the positive spectrum of the Hermitian operator $H_{\mathrm{DW}}(0; U)$) at $\alpha = 1$ (Shamir and polar-Wilson); for $\alpha > 0$ with $\alpha \ne 1$, we obtain $\lambda_g \le \mu_{\mathrm{res}}(\alpha, L_s)/a$ with $\mu_{\mathrm{res}}(\alpha, L_s) = (\alpha - 1)^{L_s}/((\alpha + 1)^{L_s} + (\alpha - 1)^{L_s})$;
   - the exact Ginsparg–Wilson overlap **valence** operator (Wilson or Shamir/Möbius kernel, $M_0 = 1$) on any quenched, staggered, naive, or finite-even-$L_s$ domain-wall sea (mixed action).
   These bounds are **not** uniform as $a \to 0$ (decaying as $\exp(-O((a^4 T \varepsilon^3)^{-1} \ln(1/(a\varepsilon))))$) or as $L_s \to \infty$, and do not cover stout-smeared links.
2. **Conditional exact $N_f = 2$ Neuberger overlap theorem (Theorem 4.3):** At fixed $a > 0$, $N_t \ge 2$, $M_0 = 1$, unsmeared links, on Lüscher-admissible fields $\mathcal{A}_{\epsilon_1}$ ($\epsilon_1 \in (0, 1/40]$), with a continuous, gauge-invariant, spatially translation-invariant $S_g$ of single-link oscillation $\le C_g$ on $SU(3)^E$: (a) **conditionally** on (H1) a uniform resolvent-trace bound $C_\pi$ and (H2) a positive limiting probability $p_0 > 0$ of a locally smooth box of radius $2R$ with plaquette defect $\le \epsilon_0 = \epsilon_1/(100 R N_t)$, we prove $\mu_0^{\mathrm{ov}}([\lambda_1, \lambda_2]) > 0$; (b) for the Wilson action, we prove (H2) with $p_0 = 1/2$ for all $\beta_g \ge \beta_0(\varepsilon, N_t, \epsilon_1)$, yielding $a\lambda_g \le C(\epsilon_1, N_t)(\ln \beta_g / \beta_g)^{1/5}$ conditionally on (H1) at that $\beta_g$. Because $\beta_g = O(\ln(1/a))$ under asymptotic freedom, this does not reach $a \to 0$ at fixed physical $T$ and $\varepsilon$.
3. **Deterministic continuum Polyakov-loop islands and one-loop potential (Theorem 5.1, Proposition 5.2):** For smooth, compactly supported, static, purely temporal, $Q = 0$ $SU(3)$ islands on $S^1_{\beta_T} \times \mathbb{R}^3$ and $0 < \lambda_1 < \lambda_2 < \pi T$, we prove $\sigma(H_A) \cap (-\lambda_1, \lambda_1) = \emptyset$, at least $2$ ($H_8$) or $4$ ($H_3$) discrete positive eigenvalues in $[\lambda_1, \lambda_2]$ for $R \ge \pi/\sqrt{\lambda_2^2 - \lambda_1^2}$, the sharp classical action $\frac{6\pi(\pi T - \lambda_1)^2}{g^2 T}\frac{R R_2}{R_2 - R}$ for $H_8$, and local $L^\infty$ stability (also on $S^1_{\beta_T} \times \mathbb{T}^3_L$, $L > 2R$). For the one-loop perturbative, constant-$A_0$, massless GPY/Weiss potential ($N_c = 3, N_f = 2$, omitting higher-loop, gradient, and nonperturbative corrections), we prove $\frac{13}{32}\pi^2 T^4 \le \Delta V_{\mathrm{1\text{-}loop}}(P) \le \frac{1}{2}\pi^2 T^4$ on $\{P \in SU(3) : -1 \in \sigma(P)\}$.
4. **Truncated interacting $N_f = 2$ hard-core caloron–anticaloron ZMZ model (Theorem 6.2):** In a phenomenological 3D grand-canonical hard-core ZMZ ensemble ($r_0 > 0$, $0 < z < 1/K_1$, overlap $\alpha(\hat{\mathbf{r}}, \xi, \bar\xi) A (r/r_0)^{-\gamma} e^{-\kappa r}$, $\gamma \ge 0$), omitting bulk modes, classical interactions outside the hard core, and size fluctuations, we prove $\chi_\pi^{\mathrm{ZMZ}} \le 4Tz/(1 - zK_1)$, exponential void-probability lower bounds, strictly positive total $\chi_\pi^{\mathrm{ZMZ}} - \chi_\delta^{\mathrm{ZMZ}}$ (including exact zero modes), and $\lambda_g^{\mathrm{ZMZ}} = 0$ with an explicit $\exp(-O(z(\ln(1/\varepsilon))^3))$ lower bound.
5. **Conditional Ginsparg–Wilson and Stieltjes criteria (Theorem 7.1, Proposition 7.2, Corollary 7.3):** Exact $N_f = 2$ Ginsparg–Wilson spectral identities (including $2k$-point single-trace differences), conditional $U(1)_A$ and $\chi_t$ bounds, the shrinking-gap bound $\liminf \lambda_g(m)/m \le \sqrt{2 C_\pi / \Delta_0 - 1}$, counterexamples showing non-equivalence between $\lambda_g > 0$ and $\chi_\pi - \chi_\delta \to 0$, a 4D-convergent subtracted Stieltjes analyticity/smoothness criterion for $g_3(z)$, and non-analyticity at $0$ of the odd valence condensate $f(m_v)$ in Theorems 3.1, 3.4(a) ($\alpha = 1$), 3.4(b), and 6.2.

## Method

- **Uniform-in-$m$ lattice surgery:** An explicit homogeneous $L^r$ Remez–Lagrange inequality on $SU(3)$ (restricting 6 of 8 angles in an $S^5 \times SU(2)$ Haar chart) eliminates all dependence on $V$ and $m$ in single-link polynomial determinant integrals, paired with Polyakov-loop-island quasimodes, a buffer-free estimate for $s_{L_s}(H)$ and $\operatorname{sgn}(H)$, and a 5D block-cyclic Pauli–Villars factorization.
- **Exact overlap:** Axial gauge fixing with temporal spreading, a complexified Combes–Thomas Hilbert–Schmidt determinant bound, Hadamard three-circles propagation, and the Schwarz lemma; at large Wilson $\beta_g$, free-energy convexity plus the free-overlap Matsubara gap proves (H2).
- **ZMZ model:** Exact 1- and 2-particle Schur-complement identities combined with a pointwise inhomogeneous Campbell–Mecke contraction (requiring no translation invariance) for $0 < z < 1/K_1$.

## Files in This Package

- `proof.md` — Complete, self-contained proof, scope calibration, per-theorem prior-art comparison table (Section 1.3), and full bibliography (Section 8.3).
- `verify.py` — Standalone offline exact and certified-ball verifier (Python `fractions`, SymPy, `python-flint` at 256-bit precision; no float literals, no `float()` calls, no `assert` statements, no network or filesystem access).
- `check_output.txt` — Exact stdout captured from running `verify.py` in a clean directory (0 bytes stderr).
- `log.md` — Timestamped (UTC) work log of literature checks, proof attempts, pitfalls, and verification runs.
- `issue_draft.md` — Draft Physics Commons solution issue (with unpopulated submission placeholders and unchecked consent boxes).
- `README.md` — This overview.

## Sources

Full bibliographic entries (31 directly opened arXiv PDFs, separated into 23 refereed journal articles and 8 conference proceedings / unrefereed preprints never used as premises, plus 8 bibliography-cited classic papers and 1 Publisher's Note (9 items total) whose full texts were not opened) are given in `proof.md` Section 8.3 and `issue_draft.md`.

## Offline Reproduction

Requires Python 3.13 (tested with `3.13.18`), `sympy` (`1.14.0`), and `python-flint` (`0.9.0`). From this directory (or a clean directory containing a copy of `verify.py`), run:

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=11 python3 -W error -I -B verify.py > out.txt 2> err.txt
diff -u check_output.txt out.txt
test ! -s err.txt
```

The script finishes in roughly one minute on a single CPU core and prints `ALL CHECKS PASSED`.
