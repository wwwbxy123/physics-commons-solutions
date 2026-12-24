# PC-5378: Obstructions to Smooth Supersymmetric $\mathrm{AdS}_5$ Black Rings in STU Gauged Supergravity

- **Problem:** PC-5378 (`PC-005378`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-5378
- **Claim:** `partial result`
- **Official checking program:** None (`verification: expert`). A standalone offline symbolic verifier (`verify.py`) is included to check the algebraic, spinorial, differential-form, Carleman, polynomial, and linearized five-dimensional supergravity identities used in `proof.md`.

## Summary of Results

In five-dimensional $U(1)^3$ gauged STU supergravity ($X^1 X^2 X^3 = 1$, $X^I > 0$, gauge coupling $g > 0$), set $X = X^1 + X^2 + X^3$ and $\lambda = (X^1)^2 + (X^2)^2 + (X^3)^2 - 2(X^1 X^2 + X^2 X^3 + X^3 X^1)$. For any smooth supersymmetric solution whose supersymmetric Killing vector $V$ ($\mathbf{g}(V, V) = -f^2$) preserves a smooth null horizon $\mathcal{H}^+$ with compact connected spacelike cross-section $H \cong S^1 \times S^2$ and is timelike on a dense open subset of the exterior, we prove (without assuming real analyticity, global $\mathrm{AdS}_5$ asymptotics, or—in Theorems 1–3—rotational symmetry):

1. **Theorem 1 (Near-horizon classification without rotational symmetry):** Using only the refereed supersymmetry-enhancement theorem of Kayani (2018), the second Killing field arises directly as the five-dimensional Killing-spinor bilinear $K(i\epsilon_1, \epsilon_2)$, and global first integrals rule out all $P \not\equiv 0$ branches for both $\alpha \equiv 0$ and $\alpha \not\equiv 0$. Thus the near-horizon geometry is uniquely the constant-scalar locally $\mathrm{AdS}_3 \times S^2$ solution of Kunduri and Lucietti (2007) with $\Delta_0 \equiv 0$, $\lambda > 0$, and $h_0 = -g X Z^1_0$ (globally a mapping torus of $S^2$ over $S^1$ with twist $R \in SO(3)$). Corollary 1.1 gives the analogous flat $\lambda = 0$, $\Delta_0 \equiv 0$ result for $H \cong T^3$.
2. **Theorem 2 (No-go for constant-sign $f$ near the horizon):** An elementary helicity-Grönwall estimate applied to the exact all-orders Gaussian null coordinate (GNC) twist equation forces $f \equiv 0$ on a smaller sub-collar on that same side whenever $f \ge 0$ or $f \le 0$ on a one-sided collar of $H$ (for $S^1 \times S^2$, $T^3$, or any closed connected orientable horizon with $\Delta_0 \equiv 0$, $h_0 = -\Phi_0 Z^1_0$, $\mathrm{div}_{\gamma_0} h_0 = 0$, and $\Phi_0 \neq 0$). Hence no smooth black ring has $V$ strictly timelike in an exterior collar of $\mathcal{H}^+$; any smooth black ring must have $f$ changing sign across an evanescent ergosurface accumulating on $\mathcal{H}^+$.
3. **Theorem 3 (Strong unique continuation and resonance quantization):** A Carleman estimate in $t = -\ln|r|$ rules out infinite-order vanishing of $\Delta = f/r$ at $r = 0$. The leading nonzero term $\Delta_k$ ($k \ge 1$) is independent of $z$ and is a nonzero $R$-invariant spherical harmonic of degree $\ell$ on $S^2$ obeying
   $$\frac{\lambda}{X^2} = \frac{k(k+1)}{\ell(\ell+1)}, \qquad 1 \le k < \ell \quad (\ell \ge 2).$$
   This excludes all horizon moduli outside a countable, dense, Lebesgue-measure-zero union of smooth real-analytic curves in $\{\lambda > 0\}$. For integer dipole charges $p^I = -\frac{g}{2\pi}\int_{S^2} \tilde F^I_0 \in \mathbb{Z}$ ($S^5$ uplift quantization), $\lambda / X^2 \le 3/16$ (so $\ell \ge 3$); $p = (-1, -1, 4)$ has smallest pair $(27, 63)$; $p = (-5, -9, 16)$ has unique pair $(1, 8)$; and $p = (-2, -5, 9)$, $(-4, -4, 10)$, and $(-1, -7, 10)$ have no resonant pair at all. In the axisymmetric case, $\ell \ge 2$ disjoint smooth timelike evanescent ergosurfaces meet $\mathcal{H}^+$ transversely.
4. **Theorem 4 (Exclusion of separable toric Kähler bases):** For any $T^2$-invariant solution (even with sign-changing $f$ and on resonant moduli), the four-dimensional toric Kähler base cannot be separable (product-toric, Calabi-toric, or ortho-toric, including exceptional cases) on any exterior sector $(0, r_*) \times (\theta_a, \theta_b)$ (or $(-r_*, 0) \times (\theta_a, \theta_b)$) of $\{f \neq 0\}$ with $P_\ell(\cos\theta) P_\ell'(\cos\theta) \neq 0$, without assuming separable Maxwell fields.
5. **Proposition 5 (Linear-order sharpness):** At every resonant modulus $\lambda / X^2 = k(k+1)/(\ell(\ell+1))$ ($1 \le k < \ell$), an explicit smooth, $\mathbb{R} \times T^2$-invariant, circular first-order perturbation with $\delta f = \varepsilon r^{k+1} d_0 P_\ell(\cos\theta)$ solves the full linearized five-dimensional KSEs, Bianchi, Maxwell, Einstein, and scalar equations.

**What remains open:** Smooth globally asymptotically $\mathrm{AdS}_5$ black rings with horizon moduli on the resonant locus $\lambda / X^2 = k(k+1)/(\ell(\ell+1))$ ($1 \le k < \ell$, a countable, dense, Lebesgue-measure-zero union of smooth real-analytic curves), sign-changing $f$ vanishing as $r^{k+1}\Delta_k + O(r^{k+2})$, and (if toric) a non-separable Kähler base near $\mathcal{H}^+$, as well as non-smooth horizons with fractional leading exponents (such as $\ell = 1$, where $\alpha_1(\alpha_1+1) = 2\lambda/X^2$ gives $\alpha_1 \in (0, 1)$).

## Files

- `proof.md` — complete proof, conventions, references, and source-access disclosures.
- `verify.py` — standalone offline symbolic verifier (Python standard library `itertools`, `sys`, plus `sympy`; no user-level floating-point literals or calls; strict `require()` checks, zero `assert` statements).
- `check_output.txt` — exact stdout of `verify.py` (Python 3.13.18, SymPy 1.14.0).
- `log.md` — UTC-timestamped record of prior-art checks, derivations, abandoned attempts, and verification runs.
- `issue_draft.md` — draft Physics Commons solution issue with placeholder fields and unchecked consent boxes.

## Offline Reproduction

Requires Python 3 (Python 3.11+ for the `-P` flag; tested with 3.13.18) and SymPy (tested with 1.14.0); no network access or external data files are used (typical single-thread runtime is about 40–100 s with under 100 MiB peak RSS). From this directory (or a clean copy containing only `verify.py`), run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
```

Compare the output against `check_output.txt` (the first line prints the Python and SymPy versions, so byte-identical matching assumes Python 3.13.18 and SymPy 1.14.0). It was also verified byte-identical under `-W error -I -B -O` and under `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.

## Sources

- J. B. Gutowski and H. S. Reall, *JHEP* 04 (2004) 048, DOI `10.1088/1126-6708/2004/04/048`, https://arxiv.org/abs/hep-th/0401129
- H. K. Kunduri and J. Lucietti, *JHEP* 12 (2007) 015, DOI `10.1088/1126-6708/2007/12/015`, https://arxiv.org/abs/0708.3695
- J. Grover, J. Gutowski, and W. A. Sabra, *JHEP* 11 (2014) 027, DOI `10.1007/JHEP11(2014)027`, https://arxiv.org/abs/1306.0017
- U. Kayani, *Class. Quantum Grav.* 35 (2018) 125013, DOI `10.1088/1361-6382/aac30c`, https://arxiv.org/abs/1801.08833
- T. Durgut and H. K. Kunduri, *Phys. Rev. D* 105 (2022) 064068, DOI `10.1103/PhysRevD.105.064068`, https://arxiv.org/abs/2111.06831
- J. Lucietti, P. Ntokos, and S. G. Ovchinnikov, *JHEP* 05 (2024) 062, DOI `10.1007/JHEP05(2024)062`, https://arxiv.org/abs/2311.06124
- D. Cassani and E. Turetta, `arXiv:2606.16986v2` (2026, unrefereed, context only), https://arxiv.org/abs/2606.16986
- U. Kayani, `arXiv:2608.22509v2` (2026, unrefereed, context/comparison only), https://arxiv.org/abs/2608.22509
