# PC-90804: Rigorous Partial Results for the 3D Lowest-Landau-Level Ginzburg–Landau Model

## Status and Scope

This package addresses **PC-90804** (*First-order melting of the vortex lattice in the three-dimensional lowest-Landau-level Ginzburg–Landau model*, issue `#5825`).

- **Primary Task ((F) vs. (C)):** **Open.** We do not decide whether a subsequential limit $g$ exhibits a first-order kink $g'_-(a_T^*) > g'_+(a_T^*)$ at some $a_T^* \in \mathbb{R}$ or is globally $C^1(\mathbb{R})$.
- **Results proved (unconditional):** `PROOF.md` establishes four self-contained theorems (with no dependence on unrefereed external certificates):
  1. **Theorem 1 (Thermodynamic limit, rate, commutativity, and universality):** Existence of $g_{\infty, L_z}(a_T) = \lim_{m \to \infty} g_{m, L_z}(a_T)$ for all $a_T \in \mathbb{R}$ and $L_z \in (0, \infty]$ with rate $O(m^{-3/4}(\log m)^{3/8})$ uniform on compact $a_T$ sets and $L_z \in [L_0, \infty]$ (resolving the first part of Milestone 2(a)); agreement of both iterated limits and the joint limit $m, L_z \to \infty$; invariance over all sequences of integer-flux magnetic tori with diverging shortest nonzero lattice vector and arbitrary magnetic boundary phases.
  2. **Theorem 2 ($C^{1,1}$ regularity on $[0, \infty)$, spectral gap, and two-point factorization):** Exact transverse factorization of the ground-state two-point function; uniform spectral gaps $E_1 - E_0 \ge 8\pi a_T^{1/2}$ and $E_1^{\mathrm{even}} - E_0 \ge 16\pi a_T^{1/2}$ and exponential decay for $a_T > 0$; uniform even Brascamp–Lieb curvature bounds on $[0, \infty)$ giving $g_{\infty, L_z} \in C^{1,1}([0, \infty))$, local uniform convergence $g_m' \to g'$ on $(0, \infty)$, and $g'_-(a_T) = g'_+(a_T)$ for all $a_T > 0$ (restricting any kink in (F) to $a_T^* \le 0$).
  3. **Theorem 3 (High-temperature analyticity and unique Borel summability):** Holomorphic continuation of $F(u) = (g(a_T) - 4 a_T^{1/2})/(4 a_T^{1/2})$ ($u = a_T^{-3/2}$) to the cardioid $\{u = r e^{i\theta} : |\theta| < \pi,\ 0 < r < \frac{1}{8}\cos^2(\theta/2)\}$; real-analyticity and strict concavity of $g$ on $(a_0, \infty)$ with $a_0 = 2(1 + \sqrt{2})^{1/3}$ via a shifted-mass ($\eta = \frac{1}{2}$) loop vertex expansion; uniform Gevrey-1 remainder bounds on $\{\operatorname{Re}(u^{-1}) > 16\}$ and unique Borel summability; exact evaluation of the perturbative coefficients $c_1 = 1$, $c_2 = -\frac{17}{8}$, $c_3 = \frac{907}{96}$ (matching the four-loop expansion in `4 a_T^{1/2} + 4/a_T - 17/(2 a_T^{5/2}) + 907/(24 a_T^4)`).
  4. **Theorem 4 (Global bounds, Abrikosov lower bound, and one-loop asymptotics):** Unconditional existence of $\beta_\infty = \lim_{m \to \infty} \beta_A(m) = \inf_{m \ge 1} \beta_A(m)$; self-contained lower bound $\beta_A(\Lambda) \ge (15 - \sqrt{33})/8$ on every integer-flux magnetic torus via a cubic Laguerre–Gaussian certificate; global cubic envelope and virial bounds (including $g(0) \in [3.9679, 4.7623]$ and $0.940 \le g'_+(0) \le g'_-(0) \le 1.6566$); low-temperature asymptotics with relative jump bound $(g'_-(a_T) - g'_+(a_T))/g'_-(a_T) \le 10 |a_T|^{-3/4}$ for $a_T \le -16$; and the sharp one-loop solid upper bound $g(a_T) \le -\frac{a_T^2}{2 b_\triangle} + c_{\mathrm{1\text{-}loop}} |a_T|^{1/2} + C_1 |a_T|^{-1}(\log |a_T|)^2$ for $a_T \le -2$.

## Computer-Assisted Steps

Only Lemma 5.2 (certifying $\lambda_+(h) \ge 1/2$ and $\lambda_-(h) \ge 10^{-3}\operatorname{dist}(h, \Lambda_1)^4$ using `mpmath.iv` directed-rounding interval arithmetic on lattice sums for $|h| \le 4/5$ and an adaptive binary bisection tree of 231 accepted leaves for $\operatorname{dist}(h, \Lambda_1) \ge 4/5$, with analytically proved truncation bounds) and the explicit decimal enclosures in Sections 1, 4, and 5 ($\hat\gamma_{1, 2}$ used in Theorems 3(c) and 4, and $g(0)$, $g'_\pm(0)$, and the relative-jump constant at $|a_T| = 16$ in Theorem 4) rely on `verify.py`. All other steps are purely analytical.

## Files

- `PROOF.md`: Complete proof document (Theorems 1–4 and supporting lemmas).
- `verify.py`: Deterministic verification script (symbolic algebra, exact diagonalization, discrete identities, and `mpmath.iv` directed-rounding interval arithmetic; uses single-threaded BLAS, contains no `assert` statements, exits `0` on pass, `1` on failure, and `2` on any extra CLI argument).
- `check_output.txt`: Exact recorded stdout from running `verify.py` (identical under normal and `-O` execution).
- `log.md`: Record of all opened sources, URLs, SHA-256 checksums, and verification runs.
- `README.md`: This file.

## Reproducing the Verification

Requires Python 3 with `numpy`, `mpmath`, and `sympy` (substitute the path to a Python 3 interpreter that has those packages if `python3` in `/usr/bin` lacks them). From this directory:

```bash
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin python3 -O -I -B -W error verify.py
```

Both commands exit `0` and produce output matching `check_output.txt` byte-for-byte. Passing any argument (e.g. `--extra`) exits `2`.
