# PC-90621: Rigorous Upper Bound on the Hard-Sphere Shear-Mode Critical Wavenumber

## Result

For the linearized three-dimensional hard-sphere Boltzmann operator $B_k = L - i k \xi_z$ on the shear sector $S \subset L^2(\mathbb{R}^3)$ in the normalization of PC-90621 ($\nu_0 = 4\sqrt{2\pi}$), we prove that at $k = 61/5 = 12.2$ the operator $B_{61/5}$ has no real eigenvalue in $(-\nu_0, 0]$ in $S$. Therefore,
$$k_c \le \frac{61}{5} = 12.2.$$

This improves the prior rigorous upper bound $k_c \le 10^6$ and resolves:
- the main task ($k_c \le 20$), and
- the stronger upper-bound milestone ($k_c \le 13$).

The lower-bound milestones ($k_c \ge 5.5$, $k_c \ge 10$), the two-sided enclosure of width at most $1$, and the endpoint statement ($\lambda(k) \to -\nu_0$ as $k \to k_c$) are not claimed in this package.

## Method

1. **Positivity and global bounds on $K$:** An exact Gaussian-integral representation of Grad's gain kernel $k_2$ proves $K_2 \ge 0$ on $L^2(\mathbb{R}^3)$, and conditional negative definiteness of $|\xi - \eta|$ proves $-K_1 \ge 0$ on $S$. Combining Rodrigues positivity, the Fourier transform of $|\xi|^{-1} e^{-|\xi|^2/8}$ (Dawson's integral), and the 3D Hardy inequality yields $0 \le K_{2,\ell} \le C_1 r^2 / ((\ell + 1/2)^2 + \kappa^2 r^2)$ on all of $(0, \infty)$ (with $\kappa^2 = 3/10$, $C_1 \le 35.076066$), complemented by a Schur bound $K_{2,\ell} \le 32\pi / r$ and a bounded-weight diagonal bound on $-K_{1,\ell}$ ($I_{K1} \le 0.745962$).
2. **Exact semiseparable kernel and Nyström–Galerkin enclosure:** Each radial kernel $\tilde K_\ell(r, s) = r s K_\ell(r, s)$ is written in exact semiseparable form of rank $\lfloor \ell/2 \rfloor + 3$ with exact rational coefficients and $\ell$-independent diagonal jump $J(r) = 8\pi[\sqrt{2/\pi} e^{-r^2/2} + r \operatorname{erf}(r/\sqrt{2})]$. On a piecewise-Legendre basis ($L = 12$, $N_e = 302$, $N_o = 285$), we obtain $0 \le K_{\ell, N} \le K_\ell \le K_{\ell, N} + B_\ell$ with bounded remainder $B_\ell$ (via integration by parts, a Schur bound on $\partial_1\partial_2 H_\ell$, and Poincaré constants for $\ell \le 7$, and directly via the global bound for $\ell \ge 8$).
3. **Saddle-point and Woodbury–Schur reduction:** Splitting $S = S_e \oplus S_o$ by $\xi_z$-parity and writing $R_k(\lambda) = (\nu + \lambda + i k \xi_z)^{-1} = W - i Z$, any real eigenvalue $\lambda > -\nu_0$ reduces to a zero of the self-adjoint Schur complement $\mathcal{S} = I - K_e^{1/2}(W - Z M_W(K_o) Z) K_e^{1/2}$ once $I - K_o^{1/2} W K_o^{1/2} > 0$. Operator monotonicity and a Woodbury–Schur congruence reduce both inequalities to finite Hermitian matrices.
4. **Validated interval cover of $(-\nu_0, 0]$:** Using Taylor models with explicit Cauchy remainders, exact angular moment recurrences (no angular quadrature), exact two-limb overflow-checked `int64` fixed-point radial-block accumulation (with all quantization and truncation errors bounded in `arb`), and a first-order affine resolvent expansion in $\lambda$, `verify.py` certifies a contiguous cover of $[0, \nu_0]$ in $s = \lambda + \nu_0$ at $k = 61/5$ (including $s = 0$, i.e., uniformly down to $\lambda = -\nu_0$).

## Files

- `proof.md` — complete, self-contained proof (Theorem 1, Lemmas 1–7, Proposition 8, and implementation bounds).
- `verify.py` — standalone offline verifier using `fractions.Fraction`, `python-flint` (`arb`/`acb`), and `numpy` (exact overflow-checked `int64` for fixed-point accumulation; `float64` solely for uncertified candidates, step sizes, recurrence padding, and rounding targets). All checks raise `RuntimeError` explicitly and remain active under `python -O`.
- `check_output.txt` — exact stdout of `verify.py 61/5` on the final files.
- `log.md` — timestamped UTC work log.
- `issue_draft.md` — draft solution issue body (with placeholders for submission metadata).

## Reproduction

Tested offline with Python `3.13.18`, `python-flint` `0.9.0`, and `numpy` `2.5.5` (no network access, no extra data files):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python -B -O -u verify.py 61/5
```

Pass `--timings` to print wall-clock and CPU timings to `stderr` while keeping `stdout` deterministic. On a single CPU thread (under `nice -n 10` on a shared machine), the recorded run completed with exit code `0` in `1967.1 s` total CPU time (`54.24 s` initialization, ~`32.8 min` total CPU; `124.02 s` initialization + `2549.6 s` cover wall-clock time, ~`44.6 min`). It certified `[0, 10.0265130995] >= [0, nu0]` (`nu0 <= 10.0265130986`) in `37` contiguous intervals with `max_gam <= (0.3990, 0.2943)`, `min_oo >= 0.7757`, `min_S0 >= +0.001439`, `min_Sd >= +0.001886`, and `e_step <= 1.1e-08` across all intervals, ending with `CERTIFIED: k_c <= 61/5 (12.2000) in 37 intervals.`

## Sources

- Physics Commons problem PC-90621, https://openrsi.foundation/openrsi-physics/#commons/p/PC-90621, and proposal issue #4227, https://github.com/OpenRSI-Foundation/physics-commons/issues/4227 (statement, conventions, and prior rigorous baseline $23/20 \le k_c \le 10^6$).
- Proposer's `PROOF.txt` (commit `979bbb1632f0fd6fbe11e7b39a381a7f9bafeb48`), https://raw.githubusercontent.com/yuema137/physics-commons-tasks/979bbb1632f0fd6fbe11e7b39a381a7f9bafeb48/problems/hard-sphere-shear-kc/PROOF.txt (checked for normalization and sector conventions only; not relied on in the proof).
- I. Karlin, "Bargmann-Fock Representation and Global Estimates for the Linearized Hard-Sphere Boltzmann Operator" (2026), https://arxiv.org/abs/2609.09548 (abstract checked for prior art only; not relied on in the proof).
