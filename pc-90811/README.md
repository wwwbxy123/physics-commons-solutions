# PC-90811: Ideal 2D Anyon Gas in a Uniform Magnetic Field

## Classification and Scope

This submission is a **partial result** for PC-90811 (issue `#6368`).

- **Open (not proved or disproved here):** The main Task (proving or disproving $\liminf_{N \to \infty} (E_N(\alpha_n, B) - E_N(\alpha_n, 0))/N \ge c|B|$ on an interval $0 < |B| \le B_0$ for every integer $n \ge 2$, with $\alpha_n = 1 - 1/n$), Milestone 1 (all sufficiently large $n \ge n_0$), Milestone 2 ($n = 2$), and the matching lower-bound half of the conjectured "Beyond" law $\frac{1}{2n}|B|\ln(1/|B|)$.
- **Proved unconditionally for the exact Hamiltonian of the Statement** (ideal point anyons, Friedrichs realization, no added repulsion, no flux smearing, fixed $\alpha$, fixed density $\rho = 1$, $N \to \infty$ at fixed $B$, both signs of $B$):
  1. **Theorem 1:** Existence of the canonical Dirichlet thermodynamic limit $u(\alpha, B; \rho) = \rho^2 e(\alpha, B/\rho)$ for all $\alpha, B \in \mathbb{R}$ and $\rho > 0$ along arbitrary sequences; joint continuity of $e$ on $\mathbb{R}^2$; equality with the Neumann limit whenever $\alpha \notin 2\mathbb{Z}$ or $B = 0$, together with a strict jump discontinuity of the upper Neumann energy density ($\limsup \le \rho\sqrt{1 - 2/\pi}\,|B| < \rho|B|$) at bosonic points $\alpha \in 2\mathbb{Z}$ when $B \ne 0$; convexity of $\rho \mapsto u(\alpha, B; \rho)$ and monotonicity of $\rho \mapsto u(\alpha, B; \rho)/\rho$; and local Lipschitzness, semiconvexity, and $\partial_B^- e \le \partial_B^+ e$ on $\mathbb{R} \setminus \{0\}$.
  2. **Theorem 2 and Corollaries 2.1–2.2:** For every $(p, k) \in \mathbb{Z}_{\ge 0} \times \mathbb{Z}$ with $\gamma = p\alpha - k \ne 0$ and $\mathrm{sgn}(B_2 - B_1) = -\mathrm{sgn}(\gamma)$, $e(\alpha, B_2) - e(\alpha, B_1) \le \frac{|\gamma|}{2}|B_2 - B_1|\ln(1/|B_2 - B_1|) + C|B_2 - B_1|$ for small $|B_2 - B_1|$. For $\alpha_n = 1 - 1/n$ ($n \ge 2$), this yields $|e(\alpha_n, B) - e(\alpha_n, 0)| \le \frac{1}{2n}|B|\ln(1/|B|) + C_0 n(n - 1)|B|$ for $0 < |B| \le \frac{\pi}{50 n^2}$ (and $C_0 n |B|$ on the two single-anyon-core sides up to $\frac{\pi}{50 n}$), establishing the exact sharp upper-bound half of the conjectured "Beyond" law (both signs of $B$, all $n \ge 2$) and ruling out faster drops. It also gives the sharp coefficient $\frac{1}{2q}$ for every reduced rational $\alpha = r/q$, uniform-in-$\alpha$ log-Lipschitz continuity with coefficient $\frac{1}{2}$, and sub-logarithmic decay $o(|B - B_0|\ln(1/|B - B_0|))$ for every irrational $\alpha$ (sharpening to $O_\alpha(|B|(\ln(1/|B|))^{2/3})$ for badly approximable irrationals and $O_{\alpha, \varepsilon}(|B|(\ln(1/|B|))^{2/3 + \varepsilon})$ for Lebesgue-almost every $\alpha$ at $B_0 = 0$).
  3. **Theorem 3:** Exact strong-field lowest-Landau-level plateaus $e(\alpha, B) = |B|$ for all $B \in (-\infty, -2\pi\alpha] \cup [2\pi(2 - \alpha), \infty)$ when $\alpha \in (0, 1]$, and for all $B \in \mathbb{R}$ when $\alpha = 0$.

The only external theorem invoked logically in the proofs is the published finite-volume zero-field Neumann lower bound of Lundholm and Seiringer (*Lett. Math. Phys.* **108**, 2523–2541, 2018). Unrefereed preprints cited for context are explicitly labeled as such, and no claim depends logically on them.

## Contents

- `PROOF.md` — Complete mathematical proof of Theorems 1–3 and Corollaries 2.1–2.2, plus an explicit scope summary and reference list.
- `verify.py` — Deterministic Python verification script (uses `sympy`, `mpmath`, `numpy`, and the standard library; contains no `assert` statements; exits with status `2` on any unexpected CLI arguments) checking the symbolic identities, algebraic bounds, explicit radial pushout profile, Ewald-summed periodic Green's function, and Bézout/Diophantine inequalities in `PROOF.md`.
- `check_output.txt` — Captured standard output of running `verify.py`.
- `log.md` — Record of every opened source, URL, PDF SHA-256 digest, and work step.
- `README.md` — This file.

## Reproducing the Verification

Run with a clean Python 3 environment containing `sympy`, `mpmath`, and `numpy`:

```bash
python3 -I -B -W error verify.py
```

The output should match `check_output.txt` byte-for-byte, with empty standard error, and the same output should be produced when `-O` is passed. Passing any extra argument (for example `python3 -I -B -W error verify.py --extra`) prints `usage: verify.py` to standard error and exits with status `2`.
