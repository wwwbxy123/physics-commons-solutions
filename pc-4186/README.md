# PC-4186: Large-$N_c$ One-Flavor $\eta'$ Scattering and the 4D Scalar Bootstrap Boundary

This directory contains a self-contained partial resolution (`Claim: partial result`) of OpenRSI Physics Commons problem **PC-4186** (*Large-$N_c$ one-flavor $\eta'$ scattering and the four-dimensional scalar bootstrap boundary*).

## Contents

- `proof.md` — Complete mathematical proofs and conditional large-$N_c$ QCD analysis:
  - **Section 1:** Conventions matching Elias Miró, Guerrieri, and Gümüş (*Phys. Rev. Lett.* **137**, 241602 (2026); `arXiv:2605.06613v1`), exact twice-subtracted fixed-$t$ dispersive sum rules, clarification of the $1/(32\pi)$ factor in `arXiv:2605.06613v1` Eqs. (11), (A13), (G1) (restored in Eq. (11) of the published PRL), exact massive $N_4$ null constraint, and exact threshold and 1-loop $\lambda\phi^4$ benchmarks.
  - **Section 2 (Theorem 1, unconditional):** Exact all-spin upper bounds $g_3 := c_{0,1}/c_{1,0} \le \frac{9}{8}$ and $0 < g_4 := c_{2,0}/c_{1,0} \le \frac{9}{128}$, exact ungapped lower bound $g_3 \ge -\frac{99}{40}$ (plus exact single-$N_4$ barrier $-\frac{129}{56}$), universal higher-spin gap lower bound $g_3 \ge -\frac{12}{L^2 - 4/3}$ for all $L^2 > 4$, and six sharpened exact-rational all-spin cubic-Sturm certificates at $L^2 \in \{6, 8, 9, \frac{289}{25}, 16, 100\}$.
  - **Section 3 (Theorem 2, unconditional):** Three explicit closed-form crossing-symmetric, Mandelstam-analytic, nonperturbatively unitary ($|S_\ell(s)| < 1$ for all even $\ell \ge 0$ and $s > 4$) primal amplitude families (Families A, B, and C), certified with zero numerical quadrature in 60-digit interval arithmetic (`python-flint`) and independently spot-checked by rigorous `acb.integral` partial-wave projections.
  - **Section 4 (Theorem 3, unconditional):** Certified $O(1)$ separation of $A = (0,0,0)$ from the upper boundaries $BC$ ($c_{1,0}^{\max}(0) > 0.0104$) and $BD$ ($c_{0,1}^{\max}(0) > 0.00125$), certified $c_{0,0} = 0$ vertical interior slice $g_3 \in [-2.219, +0.344]$, and certified 2D/3D strict interiority criteria for projective rays and parabolic super-quadratic sequences.
  - **Sections 5–6 (Theorems 4–5, conditional on standard large-$N_c$ $N_f = 1$ QCD hypotheses):** Exact Kaiser–Leutwyler $\delta$-expansion across all three quark-mass regimes inside $0 \le 2 m_{\eta'} < M_{0^{++}}$, certifying $O(1)$ separation from $BC$/$BD$ and decoupling from cusp $B$ across all three regimes (including the unitarized threshold Breit–Wigner integral $c_{1,0}^{\text{BW}} = O(N_c^{-1}) \to 0$ at $M_{0^{++}} = 2 m_{\eta'}$), strict $\operatorname{int}(\mathcal{I}_3)$ membership in Regimes I–II (including explicit 3D tetrahedron certification for 12 Witten–Veneziano ChPT benchmarks at $N_c \in \{10, 20, 30, 100\}$, $\xi \in \{0, \frac{1}{4}, \frac{1}{2}\}$) and on the proved Regime III subsets ($c_{0,0} \ge 0, g_3 \in (-2.219, +0.344)$ and $(x_0, g_3) \in [0, 2] \times [-0.15, +0.15]$), and four spectral obstructions (mass-scale hierarchy, simultaneous $1/N_c$ decoupling of $S$-wave and higher-spin residues, linear $\bar q q$ Regge intercept $\alpha_{\bar q q}(0) \approx 0.5 < 1$ with OZI-suppressed Pomeron, and $O(1)$ planar multi-meson inelasticity $B_{\text{el}}(J) < 1$ plus $2 \to 4$ production).
  - **Section 7:** Calibration of unconditional vs. conditional claims and remaining open questions (Regime III outside the certified primal interior wedge—namely $c_{0,0} < 0$ or $g_3 \in [+0.344, +9/8]$, including $g_3^{\text{BW}} \to \frac{9}{8}$ as $M_{0^{++}} \to 2 m_{\eta'}^+$; moderate finite $N_c = O(1)$ near $M_{0^{++}} \to 2 m_{\eta'}^+$; and higher-dimensional projections $\mathcal{I}_K$ for $K \ge 4$ in Regime II and $K \ge 5$ generally).
- `verify.py` — Standalone offline verification script using exclusively Python stdlib (`fractions`, `sys`) and `python-flint` (`arb`, `acb`, `ctx` at 60-digit working precision), with zero uncertified floats and zero `assert` statements.
- `check_output.txt` — Exact stdout captured from clean-environment replays of `verify.py`.
- `log.md` — Chronological UTC research, literature, computation, and audit log.
- `issue_draft.md` — Submission-ready Physics Commons issue draft.

## Reproducing the Verification

Run `verify.py` offline in a clean environment with `python-flint` installed (single-threaded, deterministic):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=11 \
  python3 -W error -I -B verify.py
```

The output matches `check_output.txt` byte-for-byte under `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` for `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.
