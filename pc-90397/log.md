# Development and Verification Log: PC-90397

## Problem selection and literature review (2026-12-23 UTC)

- Selected PC-90397 (`OpenRSI-Foundation/physics-commons#3419`), which asks whether the single-turn tent history $P(x) = \min(x - 1, 3 - x)$ on $[1, 3]$ (zero on $[0, 1]$) maximizes the leading relative crack-tip shielding $B(p)$ over all admissible real Lipschitz histories with $p = 0$ on $[0, 1]$, $p(3) = 0$, and $|p'| \le 1$ a.e.
- Checked the live tracker (`#3419` has 2 automated intake/acceptance comments only; no full solutions; 6 closed accepted partial solutions `#3573`, `#3654`, `#3674`, `#3680`, `#3716`, `#4213` and 2 reviews `#3669`, `#3698`; latest tracker check `2026-12-23T23:01:59Z`).
- Opened and read the pinned proofs of `#3419` (`21ef5a69a8f0253679fc417ed7301d65658fbce8`), `#3573` (`51a5ea5ddb5d501e41eb42ec361382cb9f7627fa`), `#3654` (`68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93`), and `#4213` (`3f2770e3c4c4454bbe2637dfd06d576218a16bb2`).
- Confirmed the exact remaining gap: `#4213` excluded $d = 1 - |p(2)| \in [1/64, 1]$ via a 261-leaf exact rational partition and integer-nodal DtN upper bounds (plus a narrow tube $\|Q_d - p\|_\infty \le d^{4/3}/200$ below $1/64$), while `#3654` proved local optimality on an existential unspecified interval $0 < d < d_0$ using two compactness arguments (small-scale rescaling on the lower lip and weak mass convergence on macroscopic intervals).

## Proof design for $0 < d \le 1/64$

- Computed 36-digit Schwarz–Christoffel centers for $\Omega_P$ (height $2\pi$), $\Omega_{\mathrm{in}}$ (height $2\pi - 1/64$), and $\Omega_{\mathrm{out}}$ (height $2\pi + 1/64$, shifted down by $1/64$), certified in Brouwer cubes of relative radius $R = 10^{-24}$ (residuals $\le 10^{-32}$, inverse Jacobian infinity norm $\approx 23$).
- Replaced `#3654`'s small-scale compactness argument with Green's second identity against the explicit harmonic measure $\phi$ of a $45^\circ$-rotated rectangle $(u_0, u_1) \times (-u_0, h_t)$ resting on $y = P(x) - \delta_* \le q(x)$, combined with Cauchy–Schwarz and closed-form hyperbolic-sine kernel bounds.
- Replaced `#3654`'s macroscopic compactness argument with:
  1. Log-harmonic Caccioppoli upper bounds on $\mu_q^U$ using $u_{\mathrm{out}}$ on the downward $90^\circ$ sector around $(2, 2\pi + 1)$ (both the $A_0 = 68/1000$ scaling bound and direct arc integrals $I_U(9/20), I_U(3/5)$).
  2. A 22-step harmonic-measure majorant $W$ on $\Omega_P$ with exact dyadic/integer knots in $(t_4, t_6)$ (`406.5` through `1078`) and exact rational weights `W_M_STR`, leaving smooth buffers around $t_4$ and $t_6$ so the corner neighborhoods are certified via the nonsingular ratio $W(w)/\tau > u_P(w)/\tau$ and semicircle distance bounds.
  3. L-notched Cauchy–Rellich bounds for $\mu_q^U([2, 3])$, $\mu_q^U([7/5, 2])$, and $\mu_q^U([1, 2])$ (with odd Schwarz reflection across $\{x = 3\}$ and $(0, 1) \times \{2\pi\}$, Hopf boundary-derivative subtraction on $[1/2, 1) \times \{2\pi\}$, and Caccioppoli notch budgets at $x = 2$ and $x = 7/5$).
- Initial implementation notes (resolved):
  - Plain 7-vertex comparison without $W$ gave an overly loose upper bound on $\mu_q^U([1, 2])$; introducing the 22-step majorant $W$ with contour at $x_L = 1/2$ and Hopf subtraction brought it well below $\mu_q^L([7/5, 2])$.
  - Replaced raw interval subtraction of $u_{\mathrm{out}} - u_P$, $f_{\mathrm{out}} - f_P$, and $W - u_P$ by first-order centered forms to remove interval-wrapping inflation, and replaced `arb.max`/`arb.min` (which widen overlapping balls into signed balls) by exact zero-radius `.lower()`/`.upper()` comparisons (`amax_lo`, `amax_hi`, `amin_lo`, `amin_hi`).
  - Replaced infinite-line distance to the upper lip with exact 5-segment Euclidean distance to the envelope of $q_{\min}$, and shifted the `cut=6` analytic-continuation switch to within $1/200$ of $y = 2\pi$ on $x \in \{1/10, 9/10\}$ and $1/20$ on $x = 1/2$ so $\operatorname{Re} w > t_6$ holds on every continued box.
  - Shrunk the $t_6$ corner half-disk radius from $2$ to $1/2$ ($x_6 = 1/40000$) so $W/\tau > u_P/\tau$ holds uniformly across the entire half-disk.
  - Replaced `dx ** 2` in `_seg_dist_lb` (which returns `nan` in `python-flint` 0.9.0 when a ball contains negative values) with exact zero-radius non-negative component distances `max(0, dx.lower(), (-dx).lower())`, and used exact `Fraction` comparisons (`r_frac >= Fraction(1, 5)` on the right, `r_frac >= Fraction(3, 5)` on the left) for the tighter `muL_lb` quadrature tolerance.

## Verification runs

- Re-ran the `#4213` verifier (`verify_all.py`) once independently: 261/261 leaves passed in 92.27 s (437,256 KiB peak RSS, exit code 0).
- Re-implemented Part 3 inside `verify.py` using `python-flint` `arb` (no `mpmath`, zero `assert` statements), keeping `data/partA_tree.json` and `data/paths.txt` verbatim from `#4213`.
- Official single-threaded run (`OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W error -I -B -O verify.py`): `5:58.95` wall (`355.82 s` reported internally), peak RSS `517,384 KiB`, exit code `0`, empty stderr (`0` bytes), output recorded in `check_output.txt` (`c_* >= [0.0001463575748 +/- 1.42e-14]`, `max_global <= [0.090799260683721005605 +/- 1.04e-22]`).
- Non-proof audit checks: AST inspection (0 `assert`, 0 banned calls), exact SymPy verification of the DtN, shape-derivative, $K_{\mathrm{top}}$ tail, bilinear cell-integration, and layer-cake identities, direct odd-mode summation checks ($m \le 1999$) of $K_{\mathrm{side}}$ and $K_{\mathrm{top}}$, 2,000 random admissible path coverage tests on the 261-leaf partition, and 11 negative/mutation tests under `-O` (CLI flags, dropped leaf, perturbed SC/barrier/majorant/threshold/BC parameters) — all passed.
- Additional rerun without `-O` (`5:53.20` wall, `516,900 KiB` peak RSS, exit code `0`, `0`-byte stderr) confirmed byte-for-byte identical certified output on every line except the four elapsed-time fields.
