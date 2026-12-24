# PC-1967: Ultraviolet Consistency Bounds on Cubic and Quartic Interactions in Relativistic Superfluid EFTs

- **Problem:** PC-1967 (`PC-001967`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-1967
- **Claim:** `partial result`
- **Official checking program:** None (`verification: expert`)

## Summary

This package proves necessary UV consistency inequalities (and a complementary realizability theorem) for the genuinely independent, field-redefinition-invariant leading-order (LO) cubic and quartic Wilson coefficients $P_3 = P'''(\mu^2)$ and $P_4 = P^{(4)}(\mu^2)$ of an isotropic, zero-temperature relativistic $U(1)$ superfluid EFT in $d \ge 3$ spacetime dimensions, without assuming unproven phonon $S$-matrix analyticity.

1. **Subtracted Leontovich–Stieltjes representation (Lemma 3.1, Corollary 3.2).** From microcausality, temperedness, passivity, and growth $f(iy) = o(y^{2m})$ along a single imaginary ray inside the forward tube (plus $f(i\sqrt{s}) = o(s^{-1})$ as $s \to 0^+$), we prove an exact Stieltjes formula for all derivatives $r \ge m$ of $\tilde G_R(i\sqrt{s}, i\sqrt{s}\boldsymbol{\xi})$ ($|\boldsymbol{\xi}| < 1$), with no uniform-growth assumption near the real axis.
2. **Quartic realizability / no-go for pure-LO dimensionless bounds (Theorem 1, Corollary 4.1).** A canonical, globally stable, strictly quartic $\Phi + \sigma + \tau$ theory (super-renormalizable in $d = 3$; renormalizable below an exponentially high Landau pole in $d = 4$) realizes every $c_s \in (0, 1)$ and every $(\lambda_3, \lambda_4) \in \mathbb{R}^2$ at tree level with $O(g^2)$ loop corrections as $g \to 0^+$. It explicitly violates the assumed-analyticity forward-amplitude bounds of Baumann–Green–Lee–Porto (2016) and Grall–Melville (2022), e.g. at $c_s^2 = 1/2$, $\lambda_3 = 0$, $\lambda_4 = -50$ ($f_{\mathrm{GM}}(1) = -387/64$, $c_4^{\mathrm{B}} = -25/16$).
3. **Two-phonon and three-phonon conserved-current bounds (Theorem 2, Corollaries 5.1–5.2, Remark 5.3).** Retaining the exact LO two-phonon spectral density of $\tilde G_R^{00}$ yields explicit two-sided interval bounds on $\lambda_3$ in all odd and even $d \ge 3$ (under stated IR EFT matching up to $\omega_*$). For $d = 3$ conformal superfluids, it strictly tightens the tree-level bounds of Creminelli–Janssen–Senatore (2022) to $b + d - 4 c_3 \ge (1 - \varepsilon)\frac{\sqrt{2}}{128\pi}\frac{\omega_*}{\mu}$ and $d \ge (1 - \varepsilon)\frac{\sqrt{2}}{1024\pi}\frac{\omega_*}{\mu}$. We also give exact $d = 3, 4$ three-phonon $P_4$ phase-space integrals (bounding $P_4$ in the $h_4$-dominated regime) and note that the $d = 3$ one-loop $\tilde G_R^{T_{xy}T_{xy}}$ cut $\propto \omega^3$ relaxes the $m = 2$ bound on $c_5$ to $c_5 \ge -\frac{\mu}{128\pi\omega_*}(1 + \varepsilon_0)$ at finite $c_1$.
4. **Contact-term-free scalar-primary and trace bounds (Theorem 3).** For a neutral scalar primary with $\Delta < d/2$, the unsubtracted ($m = 0$) sum rule proves joint convexity of $P(X, g)$ in $(\mu^2, g)$ plus a two-phonon lower bound. For a CFT deformed by a single relevant scalar primary with $\Delta \in ((d-2)/2, d/2)$, Euler homogeneity yields a two-sided bound on $u_s$ (hence $\lambda_3$) whose left-hand side depends purely on LO thermodynamics $(P_0, \epsilon, c_s, \Delta)$, together with a strict subluminal bound $c_s^2 \le c_{s,\max}^2(R) < 1$.
5. **Passive $\mu$-shifts, near-luminal bounds, and $d = 3$ luminal rigidity (Theorem 4).** Combining forward-tube subluminality $P''(X) \ge 0$ across passive ground states of $H - \mu' Q$ with Theorem 2 and collinear-IR scaling gives sharp Landau–Kolmogorov bounds on $|P_3|$, a near-luminal $c_s \to 1$ bound on $\lambda_3$ in $d = 3$, and—conditional on parity invariance and the explicit collinear-IR EFT matching hypothesis (A5c)—$d = 3$ luminal rigidity $\alpha_3 = \alpha_5 = g_{3,2} = g_{3,3} = 0$, $P_2 = P_3 = P_4 = P_5 = 0$, and $P_6 \ge 0$ at $c_s = 1$.

Explicit UV-completion checks include the $d = 3$ one-loop closed-form pressure and Schur complement for $m^2 |\Phi|^2 + \frac{\lambda}{2}|\Phi|^4$ and $m^2 |\Phi|^2 + \lambda_6 |\Phi|^6$, full two-field $(\pi, r_c)$ UV Feynman-rule matching of the two-phonon current form factors for arbitrary $V(|\Phi|^2)$, seven rational $\Phi + \sigma + \tau$ benchmark points, conformal superfluids in $d = 3, 4, 5$, and a $d = 3$ free massive Dirac fermion ($\Delta = 2 > 3/2$) negative control.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained statements, proofs, UV checks, limitations, and references.
- `verify.py` — standalone offline verification script (Python standard library, SymPy, and `python-flint`).
- `check_output.txt` — exact stdout of `verify.py` (verified byte-identical across four isolated clean-directory runs).
- `log.md` — UTC-timestamped record of prior-art searches, derivations, abandoned routes, and verification runs.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` (with four author-supplied placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3.11+ (for `-P`; tested with Python 3.13.18), `sympy` (1.14.0), and `python-flint` (0.9.0); line 2 of `check_output.txt` records the exact runtime versions. Each run takes roughly 25–35 s on one CPU thread. Copy `verify.py` into an empty directory and run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error -I -B verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error -I -B -O verify.py
PYTHONHASHSEED=11 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python -W error -B -s -P -O verify.py
```

Each invocation prints output matching `check_output.txt` byte-for-byte and exits with status 0. Note that `verify.py` uses no user-level floating-point literals or uncertified float calls; SymPy may invoke internal heuristics inside simplification, while every check terminates in exact structural equality, exact `Fraction` ordering, or certified `python-flint` `arb` ball inequalities (200-bit precision).

## Sources

Full bibliographic details and inspection disclosures (published SCOAP3 PDF vs. arXiv PDF, plus Crossref update checks) are listed in `proof.md`, Section 9.
