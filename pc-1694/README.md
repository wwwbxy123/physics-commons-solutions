# PC-1694: Sharp Single-Axion Weak Gravity Bound and Its Domain of Validity

- **Problem:** PC-1694 (`PC-001694`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-1694
- **Claim:** `partial result` (no official checking program; no catalog milestones)

## Summary of Results

In asymptotically flat (AF) $D$-dimensional gravity ($D = d + 1 \ge 4$) with Einstein term $(2\kappa^2)^{-1} R$ and periodic axion kinetic term $-f^2(\partial\theta)^2/2$ ($\theta \equiv \theta + 2\pi$), the Giddings–Strominger (GS) half-wormhole proposes $z_{\mathrm{GS}}(D) = (2/\pi)\sqrt{(D-2)/(D-1)}$ (equivalently $c_{\mathrm{GS}}(D) = (\pi/2)\sqrt{(D-1)/(D-2)}$). This package does **not** prove a universal non-perturbative quantum-gravity bound on $\sup_{n \ne 0} |n|/(\kappa f S)$ or construct a UV-complete zero-moduli theory saturating or violating $z_{\mathrm{GS}}(D)$. Within explicitly stated Euclidean effective field theory (EFT) truncations and a conditional ensemble framework, `proof.md` proves:

1. **Lemma 1 (boundary renormalization):** Vanishing of the intrinsically renormalized GHY/ADM boundary term (with $K_{\mathrm{ct}} = \sqrt{\frac{D-1}{D-2} R(\gamma)}$) on AF and Ricci-flat-cone asymptotically conical (AC) ends for $g - g_0 = o_2(r^{-(D-2)/2})$ and $R_{\mu\nu} = o(r^{-D})$, plus $o_2$ Brown–York cancellation for $C^1$ families.
2. **Theorem 1 (all-$D$ perturbative stability):** In the two-derivative, constrain-first linearized ADM Hamiltonian prescription (momenta on $i\mathbb{R}$) on $\mathbb{R} \times X^d$ ($X^d$ closed Einstein, $\hat R_{ij} = (d-1)\gamma_{ij}$), an exact $S$-deformation proves strict positivity of all scalar modes $\lambda > d$, despite a negative un-deformed throat potential for $d < \lambda < d(d-1)$ (including $\ell = 2$ on $S^d$ for every $D \ge 5$). Fixed-flux $\lambda = 0$, $\lambda = d$, and vector modes are pure gauge in the bulk, and TT modes are strictly positive on $H^1(\mathbb{R})$ iff $\lambda_L \ge \lambda_c(D) = (d-1)(9-d)/4$ (satisfied on $S^d$ and $S^d/\Gamma$ for all $D \ge 4$; violated by Einstein products for $5 \le D \le 9$).
3. **Theorem 2 and Proposition 1 (symmetry-free rigidity and 4D wormring):** For smooth complete $K \ge 2$ AF/AC saddles with $g - g_0 = O_2(r^{-\tau})$ ($\tau > 0$), exact $\star H$, and $R_{\mu\nu}^{\mathrm{extra}}\nabla^\mu\vartheta\nabla^\nu\vartheta \ge 0$, $\max_a \vartheta_a - \min_a \vartheta_a \ge \frac{\pi}{\kappa f}\sqrt{(D-1)/(D-2)}$, with equality iff $K = 2$ and the saddle is warped GS (strict for $K \ge 3$; for $K = 2$ pure Einstein–axion with $\tau > (D-2)/2$, $|n|/(\kappa f S_{\mathrm{hw}}) \le z_{\mathrm{GS}}(D)$). For $K = 2$ massless axion–dilaton ($f(\varphi) = f_0 e^{\beta\kappa\varphi/2}$, $V = 0$, $\tau > 0$, exact $f^{-2}\star H$, $(H, d\varphi) \not\equiv (0,0)$, possibly unequal $\varphi_\pm$), no smooth saddle exists for $\beta \ge \beta_c = 2\sqrt{(D-2)/(D-1)}$, with a sharp two-sided bound for $0 < \beta < \beta_c$. In $D = 4$, the non-spherical wormring on $(S^2 \times S^2) \setminus \{p_+, p_-\}$ has $z_{\mathrm{wr}} = \sqrt{2}/\pi$, pointwise $R_{\mu\nu\rho\sigma}^2 = 3 R^2$, $\mathcal{G} \equiv 0$, $W_{\mu\nu\rho\sigma}^2 = \frac{4}{3} R^2$, and an exact closed-form $\int_M \sqrt{g_4}\, R^2$.
4. **Theorem 3 and Corollary 1 (four-derivative EFT and EGB+$U(X)$):** The parity-even shift-symmetric four-derivative EFT reduces to $(\alpha_{\mathrm{GB}}, c_4^{\mathrm{GB}})$, with tree-level $\sigma\sigma \to \sigma\sigma$ contact coupling $g_2 = 2 c_4^{\mathrm{GB}} = 2(a_2 + \rho_D \kappa^4 a_5)$, $\rho_D = (D-3)(3D-4)/[(D-1)(D-2)]$, while the half-wormhole shift is controlled by $c_{\mathrm{eff}} = c_4^{\mathrm{GB}} - \rho_D \kappa^4 \alpha_{\mathrm{GB}}$. On $(\tilde\alpha, \gamma_c) \in [-1/16, 1/16] \times [-1/64, 1/64]$, the truncated EGB+$U(X)$ theory (both $U_{\mathrm{tr}}$ and exact Legendre dual $U_{\mathrm{dual}}$) admits a unique smooth $O(D)$-symmetric AF Einstein-branch wormhole obeying $\partial S_{\mathrm{hw}}/\partial |n| = \vartheta_\infty$ and a controlled first-order expansion with quadratic remainder (exact $+32\pi^2 \alpha_{\mathrm{GB}}$ in $D = 4$). For $D \ge 5$ and two-sided polynomially bounded positive prefactors $c_- n^{-p} \le Z_n \le c_+ n^p$ ($c_\pm > 0$, $p \ge 0$), the flux sum retains critical point $y_c = c_{\mathrm{GS}}(D)/(\kappa f)$, converges at $y = y_c$ when $c_{\mathrm{eff}} < 0$, and obeys an explicit stretched-exponential asymptotic as $y \to y_c^-$ when $c_{\mathrm{eff}} > 0$.
5. **Theorem 4 (massive saxion, no massless moduli):** Exact Smarr relation, first law, and $\frac{d}{dQ}(S_{\mathrm{WH}}/Q) = \frac{2}{(D-2)Q^2} S_V \ge 0$ along $C^1$ families of two-ended AF/AC saddles with $V \ge 0$ and exact $f^{-2}\star H$; rigorous fixed-charge existence and $O(m^{-4})$ action asymptotic for $f = f_0 e^{\beta\kappa\varphi/2}$ (all $\beta > 0$), $V = \frac{1}{2} m^2 \varphi^2$ ($m > 0$), and $m r_0 \ge \max(4\beta d, 2\sqrt{d(3d+1)})$, giving $|n|/(\kappa f_0 S_{\mathrm{hw}}(n)) > z_{\mathrm{GS}}(D)$ at large $|n|$ with limit $z_{\mathrm{GS}}(D)$; exact harmonic-time Picone identity (with a $D \ge 5$ lower bound on $m a_0$ for $\beta_c < \beta < 2\sqrt{(d-1)/(d-2)}$ under $2\kappa^2 a^2 V \le (1-\eta)(d-1)^2$); and the exact static $\mathbb{R} \times S^d$ cylinder with zero action density and linearized thresholds $\beta_\pm(D) = \beta_c/(1 \mp 1/\sqrt{2d})$.
6. **Proposition 2 and Section 8:** Conditional Stieltjes and Fourier/Paley–Zygmund reductions (the latter with finite kurtosis bound $K_4$), exact Poisson-kernel ($\kappa_3/\kappa_2^2 \to 3/\sqrt{\lambda} \ge 3$), log-normal, and Bernoulli-mixture ensembles, explicit conditions (H1)–(H5), and 200-bit `arb`-certified constants for $D = 4, \dots, 11$ plus tree-level string/M-theory benchmarks (with massless moduli, outside PC-1694's strict no-massless-moduli domain).

## Method and Verification

All proofs in `proof.md` are analytic and self-contained (constrain-first ADM reduction and $S$-deformation, Bochner divergence identities, $\mathrm{AdS}_2$ dilation current, Maupertuis action and Hadamard-lemma smoothness, overshoot–undershoot shooting with a backward-$\cosh$ barrier and maximum-principle comparison, Picone's identity, and Paley–Zygmund/reverse Fatou). The standalone offline script `verify.py` checks all symbolic identities, exact-rational bounds, the full 256-component 4D wormring Riemann/Gauss–Bonnet calculation (over $\mathbb{Q}(x, y, \mu)$ via `flint.fmpz_mpoly`), `acb.integral` cross-checks, and all 200-bit `arb`-certified 6-decimal table entries, using zero floating-point literals, zero `float()` calls, and zero `assert` statements.

## Files

- `proof.md` — full statements, prior-art comparison table, proofs, certified tables, and bibliography.
- `verify.py` — standalone offline verifier (Python 3.13, `sympy`, `python-flint`).
- `check_output.txt` — exact captured stdout of `verify.py` (verified byte-identical across 4 isolated clean-directory replays with 0-byte stderr).
- `log.md` — UTC-timestamped work log of searches, derivations, errors, and verification runs.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.
- `README.md` — this file.

## Sources

Full bibliographic details appear in `proof.md` (45 directly opened arXiv PDFs: 32 published and 13 unrefereed preprints never used as premises; plus 4 classic papers cited strictly for historical attribution via verified INSPIRE-HEP and Crossref metadata, with 0 updates/errata across all 36 distinct DOIs). Key catalog sources are arXiv:hep-th/0601001v2, arXiv:2201.08380v2, arXiv:2605.05305v1, arXiv:2609.32063v1, and arXiv:2611.23392v1.

## Reproduction

In an environment with Python 3.13.18, SymPy 1.14.0 (with mpmath 1.3.0), and python-flint 0.9.0, run from this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```
