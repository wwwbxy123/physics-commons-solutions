# PC-90621: Rigorous Two-Sided Enclosure and Endpoint Limit for the Hard-Sphere Shear-Mode Critical Wavenumber

## Result

For the linearized three-dimensional hard-sphere Boltzmann operator $B_k = L - i k \xi_z$ on the shear sector $S \subset L^2(\mathbb{R}^3)$ in the normalization of PC-90621 ($\nu_0 = 4\sqrt{2\pi}$), we prove that the critical wavenumber satisfies
$$\frac{479}{40} < k_c \le \frac{1199}{100}$$
(i.e., $11.975 < k_c \le 11.99$, an enclosure of width at most $\frac{3}{200} = 0.015$), and that there exists a unique maximal real branch $\lambda : [0, k_c) \to (-\nu_0, 0]$ of eigenvalues of $B_k$ in $S$ with $\lambda(0) = 0$ (every real branch on $[0, \kappa)$ satisfies $\kappa \le k_c$ and coincides with $\lambda|_{[0, \kappa)}$). The branch $\lambda$ is real-analytic and strictly decreasing on $[0, k_c)$, and satisfies
$$\lim_{k \uparrow k_c} \lambda(k) = -\nu_0.$$

This improves the prior rigorous baseline $23/20 \le k_c \le 10^6$ and the earlier accepted upper bound $k_c \le 38$ in #5331 (and supersedes our earlier upper-bound-only submission #5392, which proved $k_c \le 61/5 = 12.2$), resolving the main task and every milestone listed in PC-90621:
- Upper bound: $k_c \le 20$ (main task / success) and $k_c \le 13$.
- Lower bound: $k_c \ge 5.5$ and $k_c \ge 10$.
- Both: a two-sided enclosure of width at most $1$ (here width at most $3/200 = 0.015$).
- How the branch ends: $\lambda(k) \to -\nu_0$ as $k \uparrow k_c$ (for the unique maximal real branch, ruling out crossings, bifurcations off the real axis, and oscillation).

The enclosure is consistent with the proposer's non-rigorous numerical estimate $k_c \approx 11.9$ with stated uncertainty $0.1\text{--}0.2$ (with mean free path $\ell = 1/(2\sqrt{2}\pi) \approx 0.11254$, $k_c \ell \approx 1.35$).

## Method

1. **Positivity, global bounds, and angular integration by parts:** An exact Gaussian-integral representation proves $K_2 \ge 0$ on $L^2(\mathbb{R}^3)$, and conditional negative definiteness of $|\xi - \eta|$ proves $-K_1 \ge 0$ on $S$. Rodrigues positivity, the Fourier transform of $|\xi|^{-1} e^{-|\xi|^2/8}$ (Dawson's integral), and the 3D Hardy inequality give $0 \le K_{2,\ell} \le C_1 r^2 / ((\ell + 1/2)^2 + \kappa^2 r^2)$ ($\kappa^2 = 3/10$, $C_1 \le 35.076066$), complemented by $K_{2,\ell} \le 32\pi/r$, a bounded-weight diagonal bound on $-K_{1,\ell}$ ($I_{K1} \le 0.745962$), a uniform Sonin bound $y_\ell(\mu)^2 \le 3/4$ on $|\mu| \le 1/2$ for all $\ell \ge 1$, a Plancherel–Yukawa radial $L^2$ bound $\int_0^\infty \tilde K_\ell(r, s)^2\, ds \le \alpha_\ell r^3$ ($C_D \le 1.288354$), a global $\|r^{-1} K_\ell^{1/2}\|^2 \le M_\ell$ bound (at $\kappa^2 = 0$), and an angular integration-by-parts inequality for $R^2 = \frac{i}{kr}\partial_\mu R$ weighted by $1 - \mu^2$ that cancels the $a^{-1}$ singularity of $W^2 - Z^2$ uniformly down to $\lambda = -\nu_0$.
2. **Exact semiseparable kernel and Nyström–Galerkin enclosure:** Each radial kernel $\tilde K_\ell(r, s) = r s K_\ell(r, s)$ has exact semiseparable rank $\lfloor \ell/2 \rfloor + 3$ with exact rational coefficients and $\ell$-independent diagonal jump $J(r) = 8\pi[\sqrt{2/\pi} e^{-r^2/2} + r\operatorname{erf}(r/\sqrt{2})]$. On a piecewise-Legendre basis up to $L_{\max} = 20$ ($N_e = 551$, $N_o = 504$), we obtain $0 \le K_{\ell, N} \le K_\ell \le K_{\ell, N} + B_\ell$ (Peano/Poincaré + Schur bound for $\ell \le 9$; direct Bound A for $\ell \ge 10$).
3. **Saddle-point and codimension-$1$ Woodbury–Schur reduction:** Splitting $S = S_e \oplus S_o$ by $\xi_z$-parity, real eigenvalues $\lambda > -\nu_0$ correspond to zeros of the self-adjoint Schur complement $\mathcal{S}(k, \lambda) = I - K_e^{1/2}(W - Z M_W(K_o) Z) K_e^{1/2}$ whenever $I - K_o^{1/2} W K_o^{1/2} > 0$. Finite-matrix upper and lower bounds plus a codimension-$1$ Woodbury–Schur criterion certify $\mu_1 > 0$, $\mu_1 < 0$, and $\operatorname{rank} E_{(-\infty, \eta_1/2]}(\mathcal{S}) \le 1$, and Feynman–Hellmann gives $\partial_\lambda \mu_1 = (\|f_e\|^2 - \|f_o\|^2)/\|h_e\|^2$ and $\partial_k \mu_1 = \frac{2}{k}(\|h_e\|^2 - \|a^{1/2} f_e\|^2)/\|h_e\|^2 = \frac{2}{k}\langle f_o, (-L_o + \lambda) f_o \rangle / \|h_e\|^2$ (with $f_o \ne 0$, hence automatically positive whenever $\lambda > -19/2$) at every zero.
4. **Three-part continuation and endpoint:**
   - **Part A ($k \in [0, 35/8]$):** Certifies $-L_o \ge 19/2$ (in particular $\ge 9$) on $S_o$ and $-L_e \ge 13/2$ on $S_e \ominus \mathbb{C}\psi_0$ at $k = 0$; Lyapunov–Schmidt reduction yields the unique real-analytic strictly decreasing branch in $[-9/2, 0]$ on $[0, 35/8]$.
   - **Part B ($k \in [35/8, 191/16]$):** Adaptive 2D $(k, \lambda)$ macro-boxes ($25$ macro-boxes, $69$ overlapping horizontal-edged rectangles) with exact dyadic segment and sub-box coverage (using single-vector Schur-complement sign bounds and updated sub-box trial vectors), certifying $I - T_{oo} > 0$, codimension-$1$ gap $\gamma_2 > 0$, $\mu_1 > 0$ (top), $\mu_1 < 0$ (bottom), and $\partial_\lambda \mu_1 > 0$, $\partial_k \mu_1 > 0$ at every zero.
   - **Part C/D ($[191/16, 12] \times (-\nu_0, -\nu_0 + s_{\mathrm{top}}]$):** $7$ contiguous horizontal strips starting at exact $s = 0$ ($\lambda = -\nu_0$) up to exact $s_{\mathrm{top}} = 21179761/268435456$ ($> s_{\mathrm{lo}}(k_-) = 394139/8388608$), certifying $I - T_{oo} > 0$, $\gamma_2 > 0$, $\mu_1 > 0$ on the right and top edges, and $\partial_\lambda \mu_1 > 0$, $\partial_k \mu_1 > 0$ at every zero via a preconditioned eigenvector contraction, a four-shell small-$r$ bootstrap, and the angular integration-by-parts bound. Monotonicity and the implicit function theorem force $\lim_{k \uparrow k_c} \lambda(k) = -\nu_0$ and uniqueness of the maximal branch. On the first strip, with $s_0 = 1/1048576 = 2^{-20}$, certifying $\mu_1(479/40, -\nu_0 + s_0) < 0$ and $\mu_1(1199/100, -\nu_0 + s) > 0$ for all $s \in (0, s_0]$ sharpens the enclosure to $479/40 < k_c \le 1199/100$.

## Files

- `proof.md` — complete, self-contained proof (Theorem 1, Lemmas 1–7, 3b, 9–11, Propositions 8 and 12, and implementation bounds).
- `verify.py` — standalone offline verifier using `fractions.Fraction`, `python-flint` (`arb`/`acb`/`fmpz_mat`), and `numpy` (exact overflow-checked `int64` for two-limb fixed-point radial-block accumulation; `float64` and Python `float` solely for uncertified candidates, weighted Cauchy–Schwarz weights, step/box sizes, $\tau$ choices, sub-box splitting and fast-screen `eigvalsh` checks, recurrence padding lengths, integer rounding targets, and initial guesses in `choose_dyadic_exp` and directed-rounding formatters, plus non-certified decimal display of exact rational coordinates and diagnostic messages). All checks raise `RuntimeError` explicitly and remain active under `python -O`.
- `check_output.txt` — exact stdout of `verify.py` on the final files.
- `log.md` — timestamped UTC work log.
- `issue_draft.md` — draft solution issue body (with placeholders for submission metadata).

## Reproduction

Tested offline with Python `3.13.18`, `python-flint` `0.9.0`, and `numpy` `2.5.5` (no network access, no extra data files):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python -I -B -O -u verify.py
```

Passing `--timings` prints per-step wall/CPU timings and adaptive-retry diagnostics to `stderr` only; `stdout` is deterministic and unaffected. On a single CPU core (`nice -n 10`), the `-I -B -O -u` run (with `--timings`) completed with exit status `0` in `3:47:37` wall time (`13655.5s` internal wall, `13526.3s` internal CPU; `13465.29s` user, `62.34s` system, `99%` CPU) and peak RSS `3,779,284 KiB` (about `3.60 GiB`), producing the `81`-line (`10,125`-byte) `check_output.txt`. A second offline replay from a clean directory containing only `verify.py` (`PYTHONHASHSEED=1`, `python -I -B -u verify.py`, without `-O` or `--timings`) completed with exit status `0` in `13464.52s` wall time (`3:44:24.52`; `13270.15s` user, `61.57s` system) and peak RSS `3,790,376 KiB` (about `3.61 GiB`), with `0` bytes on `stderr`, no stray files created, and `stdout` byte-identical to `check_output.txt`.

The output ends with:

```text
CERTIFIED: 479/40 (11.975000) < k_c <= 1199/100 (11.990000), width <= 3/200 (0.015000), and lim_{k -> k_c^-} lambda(k) = -nu_0.
```

## Sources

- Physics Commons problem PC-90621, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90621, and proposal issue #4227, https://github.com/OpenRSI-Foundation/physics-commons/issues/4227 (statement, conventions, and prior rigorous baseline $23/20 \le k_c \le 10^6$).
- Earlier submission #5392, https://github.com/OpenRSI-Foundation/physics-commons/issues/5392 (pinned commit `3c797c099e535439a439a338a8461eaf9ce6c619`; our earlier upper-bound-only package proving $k_c \le 61/5 = 12.2$, extended and superseded here).
- Proposer's `PROOF.txt` (commit `979bbb1632f0fd6fbe11e7b39a381a7f9bafeb48`), https://raw.githubusercontent.com/yuema137/physics-commons-tasks/979bbb1632f0fd6fbe11e7b39a381a7f9bafeb48/problems/hard-sphere-shear-kc/PROOF.txt (checked for normalization and sector conventions only; not relied on in the proof).
- I. Karlin, "Bargmann-Fock Representation and Global Estimates for the Linearized Hard-Sphere Boltzmann Operator" (2026), https://arxiv.org/abs/2609.09548 (abstract checked for prior art only; not relied on in the proof).

*(Note: we are aware of the earlier accepted submission #5331, https://github.com/OpenRSI-Foundation/physics-commons/issues/5331, posted 2026-12-23T07:57:47Z, accepted with grade B on 2026-12-23, reporting $k_c \le 38$ with no milestone met; this submission does not use, copy, or rely on #5331.)*
