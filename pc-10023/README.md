# PC-10023: Light Particle Towers in Axion Monodromy Inflation

This release package provides a partial resolution (`Claim: partial result`) of OpenRSI Physics Commons problem **PC-10023** (`PC-010023`), analyzing light particle tower decay rates, moduli backreaction, vacuum destabilization, and parametric scale separation in four-dimensional string models of large-field axion monodromy inflation.

## Contents

- `proof.md`: Complete, self-contained mathematical derivations and proofs (Sections 1–7), establishing:
  - **Section 2 (Lemma 2.1, Theorems 2.2–2.3):** Universal multi-Kähler no-scale breathing-mode e-fold, proper-excursion, and time-average deceleration ceilings for arbitrary $h^{1,1}_+ \ge 1$ and arbitrary positive complex-structure / D7 / penumbral / warped anti-D3 potentials ($p_{\min} = 2$ and $p_{\min} = 4/3$), plus exact conservation laws closing the finite-distance Type $\mathrm{I}_{0,1}/\mathrm{I}_{1,1}$ counterexample when dynamical Kähler volume is restored.
  - **Section 3 (Theorem 3.1, Proposition 3.2, Theorem 3.3):** Exact one-modulus F-theory proper fixed-point identity, exhaustive classification of leading $\mathrm{II}_{0,0}, \mathrm{III}_{0,0}, \mathrm{V}_{1,1}$ sectors (correcting the factor-of-2 misprint in Eq. (5.10) of arXiv:2510.12879), hyperbolic turning ceiling $\Omega/(3H) \le \sqrt{2\epsilon/(9C)}$ at infinite-distance boundaries, and an explicit on-shell four-flux Type IIB GKP cosmology with a proper global Lyapunov function (strictly convex in $(x, \log P)$) violating naive $\lambda_{\mathrm{dyn}} \ge 1/\sqrt{2}$ and $\lambda_V \ge 1/\sqrt{2}$ for every non-growing $10\mathrm{D}$ Type IIB tower ($\lambda_{\mathrm{KK,dyn}} = \sqrt{2/5} < 1/\sqrt{2} < \lambda_{\mathrm{KK,geod}} = \sqrt{2/3}$).
  - **Section 4 (Theorems 4.1–4.3):** Exact full-metric valley tower rates, five-family stringy uplift no-go, and exact quintic saddle-node fold with certified proper distances in Type IIB Model C1; exact Type IIA DGKT stability and tower dichotomy (exposing a transverse $\mathrm{AdS}_4$ BF-violating instability $m_\perp^2/H_{\mathrm{AdS}}^2 = \sqrt{13} - 7 < -9/4$ on large-$\rho$ RR Branch 1 and no real Branch 2 solution, contrasted with the strictly positive-definite $4\times 4$ Hessian of NS Branch 1 where $\lambda_{\mathrm{KK}}^{\mathrm{valley}} \approx 0.7757 > 1/\sqrt{2} > \lambda_s^{\mathrm{valley}} \approx 0.6649$); exact rational valley parametrization, previously overlooked saddle-node bifurcation at $(\mu/h)_{\mathrm{crit}} \approx 0.03323$, global tower-rate ceiling $\lambda_{\mathrm{KK},l}^{\mathrm{valley}} \le 0.3434$, and global Sturm-certified Sylvester Hessian stability split in Model O1; and exact quantized flux collapse $1/(\mu_1 q_1) \le 1$ in Model O2.
  - **Section 5 (Theorems 5.1–5.2):** Exact four-field KKLT $+ \mu\Phi^2 + D/\tau^p$ ($p \in \{2, 3\}$) analysis proving identical vanishing of the $\theta^4$ term and unconditionally closing the conjectured small-$\mu$ loophole for all tachyon-free uplifted Minkowski minima with $a\tau_0 \ge 20$ ($\Theta_{\max} < 2\,M_P$, $\Theta_{\mathrm{hilltop}} < \sqrt{2}\,M_P$ globally on the inward branch); plus exact LVS saddle-node destabilization constants separating unwarped quantized D7 obstruction ($\Theta_{\mathrm{destab}} \ll M_P$) from a controlled $4\mathrm{D}$ EFT trans-Planckian slow-roll window for warped/suppressed monodromy (with a self-consistent KS throat benchmark at $K = 5$) keeping every bulk and redshifted KS throat KK and string tower parametrically above $H$.
  - **Section 7:** Explicit inventory of the four open ten-dimensional UV-completion obstructions justifying `Claim: partial result`.
- `verify.py`: Standalone offline verification script using Python 3.13.18 (`fractions.Fraction`), `SymPy 1.14.0`, and `python-flint 0.9.0` (`arb` 50-digit certified ball arithmetic). Contains zero floating-point literals, zero `float()` calls, zero `assert` statements, zero network or subprocess calls, and strict `type(cond) is bool` `require()` guards.
- `check_output.txt`: Exact deterministic stdout (`ALL 26905 CERTIFIED CHECKS PASSED.`) captured from clean-environment single-threaded execution of `verify.py` (zero stderr bytes).
- `log.md`: UTC-timestamped research, literature-audit, and verification log.
- `issue_draft.md`: Submission draft formatted for OpenRSI Physics Commons with explicit placeholders and unchecked consent boxes.

## Reproducing the Verification

Run `verify.py` from any clean working directory with Python 3.13, `SymPy 1.14.0`, and `python-flint 0.9.0` installed (single-threaded, warnings as errors, isolated mode):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONHASHSEED=11 \
  python3 -W error -I -B verify.py
```

The output matches `check_output.txt` byte-for-byte with exit status `0` and empty stderr across `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` (`PYTHONHASHSEED=11, 22`).
