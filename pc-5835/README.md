# PC-5835: Smooth Vacuum Metrics Realizing Cohomological Deformations of Hyperbolic Extremal Horizons

- **Problem:** PC-5835 (`PC-005835`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-5835
- **Claim:** `partial result` (no official checking program; expert verification)

## Summary of Results

Let $\Lambda < 0$, and let $(S, \gamma)$ be a closed, connected, orientable smooth hyperbolic surface of genus $\mathfrak{g} \ge 2$ with $\operatorname{Ric}(\gamma) = \Lambda \gamma$ (disconnected surfaces follow componentwise). We study smooth ($C^\infty$) four-dimensional Lorentzian vacuum metrics ($\operatorname{Ric}(g) = \Lambda g$, signature $(-,+,+,+)$) near a degenerate Killing horizon $\mathcal{H}$ of a nowhere-vanishing null Killing generator $K$ ($\nabla^g_K K = 0$ on $\mathcal{H}$) with embedded spacelike cross-section $(S, \gamma)$ and near-horizon geometry $\mathrm{AdS}_2 \times S$. Call $(S, \gamma)$ *non-resonant* if $\lambda_n := (n^2 + n - 2)|\Lambda| \notin \operatorname{spec}(-\Delta_\gamma)$ for all integers $n \ge 2$, and *resonant* otherwise.

1. **Exact untwisting bijection (Theorem 1, every $(S, \gamma)$).** Extending Gaussian null coordinates (GNC) in $v$ to $\mathbb{R} \times (-\varepsilon, \varepsilon) \times S$, replacing $dv$ by $dv + \alpha$ ($\alpha \in Z^1(S)$), and reconstructing GNC adapted to $(\partial_v, S_0)$ defines an exact additive group action $T_\alpha$ of $Z^1(S)$ on smooth vacuum GNC germs $\mathcal{G}(S, \gamma)$, preserving local isometry type (and real-analyticity for real-analytic $\alpha$). Every germ decomposes uniquely as $g = T_{A + df}(g_0)$ with $g_0 \in \mathcal{G}_0(S, \gamma)$ ($\mu_0^{(1)} = C\gamma$), $A \in \mathcal{H}^1(S, \gamma)$ ($A = -\frac{1}{2}\xi$ in Katona–Lucietti Prop. 2, with $[A] = \frac{1}{2\Lambda}[\beta^{(2)}]$), and zero-mean $f \in C^\infty_0(S)$. Thus $(g_0, A) \mapsto T_A(g_0)$ is a bijection between $\mathcal{G}_0(S, \gamma) \times (\mathcal{H}^1(S, \gamma) \setminus \{0\})$ and normalized germs with $A \ne 0$: a locally non-model smooth (or real-analytic) germ exists with $A \ne 0$ if and only if one exists with $A = 0$.
2. **Smooth infinite-jet determination (Theorem 2, every $(S, \gamma)$).** Any two smooth $v$-independent GNC vacuum metrics with horizon data $(\Lambda, 0, \gamma)$ (arbitrary harmonic data, resonant or non-resonant $S$) that share the same infinite transverse Taylor jet at $\rho = 0$ coincide identically on a one-sided collar $[0, \varepsilon') \times S$ (and likewise on $(-\varepsilon', 0] \times S$, hence on $(-\varepsilon', \varepsilon') \times S$).
3. **Complete smooth classification on non-resonant $(S, \gamma)$ and exact moduli (Theorem 3).** On every non-resonant $(S, \gamma)$, $\mathcal{G}_0(S, \gamma) = \{g_{C, 0} : C \in \mathbb{R}\}$, so every smooth germ equals $T_{A + df}(g_{C, 0})$ and embeds isometrically (preserving $\mathcal{H}$ and $K$) onto an open neighborhood of the graph cut $\{v = f(x), \rho = 0\}$ in the $v$-complete twisted model $(\mathbb{R} \times I_C \times S, g_{C, A})$ (or of $S_0$ in $g_{C, A + df}$, and of $S_0$ in $g_{C, A}$ when $f = 0$). No locally different smooth vacuum germ exists on a non-resonant $(S, \gamma)$, and normalized germs are real-analytic. For $(C, A) \ne (0, 0)$, $\mathfrak{isom}(U, g_{C, A}) = \mathbb{R}\partial_v$ on every connected neighborhood $U$ of $S_0$, so any isometric embedding between twisted models automatically preserves the horizon. Under arbitrary isometries ($a \in \mathbb{R}^\times$, $\psi \in \Gamma_S := \operatorname{Isom}(S, \gamma)$), the $A \ne 0$ moduli space is $(\mathbb{RP}^{2\mathfrak{g}} \setminus \{[1 : 0]\})/\Gamma_S$, splitting into the $C \ne 0$ extremal hyperbolic Schwarzschild–AdS stratum $(H^1(S; \mathbb{R}) \setminus \{0\})/\Gamma_S$ (dimension $2\mathfrak{g}$, stabilizer $\{(1, \psi) : \psi^* [A] = [A]\}$) and the $C = 0$ $\mathrm{AdS}_2 \times S$ stratum $\mathbb{RP}^{2\mathfrak{g}-1}/\Gamma_S$ (dimension $2\mathfrak{g} - 1$, stabilizer $\{(a, \psi) \in \{\pm 1\} \times \Gamma_S : \psi^* [A] = a [A]\}$). Fixed-generator, marked, time-orientation-preserving ($a > 0$), and spatially orientation-preserving ($\operatorname{Isom}^+(S, \gamma)$) variants are also given.
4. **Teichmüller genericity and nonemptiness (Theorem 4, Corollary 4.1).** For every $\mathfrak{g} \ge 2$ and $n \ge 2$, the resonant locus $\mathcal{Z}_n = \{[h] \in \mathcal{T}_{\mathfrak{g}} : n^2 + n - 2 \in \operatorname{spec}(-\Delta_h)\}$ is nonempty, closed, nowhere dense, and of Lebesgue and Weil–Petersson measure zero. Hence the non-resonant locus is a dense $G_\delta$ of full Lebesgue and Weil–Petersson measure in $\mathcal{T}_{\mathfrak{g}}$ (and a dense $G_\delta$ of full Weil–Petersson measure in $\mathcal{M}_{\mathfrak{g}}$).
5. **Resonant surfaces (Proposition 5).** On a resonant $(S, \gamma)$ with $n_0 = \min\{n \ge 2 : \lambda_n \in \operatorname{spec}(-\Delta_\gamma)\}$, normalized $A \ne 0$ germs inject into $\mathcal{F}_0(S, \gamma) \times (\mathcal{H}^1(S, \gamma) \setminus \{0\})$ and agree with $T_A(g_{C, 0})$ through weight $n_0 - 1$, with zero obstruction at weight $n_0$ (including $n = 2$, where new data appear only if $4|\Lambda| \in \operatorname{spec}(-\Delta_\gamma)$) and a $2\dim\ker(-\Delta_\gamma - \lambda_{n_0})$-dimensional space of deviations. Under $\lambda_m \notin \operatorname{spec}(-\Delta_\gamma)$ for all $m > n$ (or $C = 0$ and $\lambda_{kn} \notin \operatorname{spec}(-\Delta_\gamma)$ for all $k \ge 2$), unique **formal, convergence-unchecked** all-order extensions exist (with $(F, h, \mu)$ supported on powers of $\rho^n$ in the latter case), giving Borel-summed smooth metrics with $\operatorname{Ric}(g) - \Lambda g = O(|\rho|^\infty)$ after applying $T_A$. Any non-model jet first departing at weight $n \ge 2$ has $c_n = -4(n-1)n(n+1)(n+2) \ne 0$ in its leading Kretschmann/Pontryagin perturbations, preventing any local isometry from any open set meeting $\mathcal{H}$ into any model $g_{C', A'}$.

**What remains open.** Whether a resonant surface $(S, \gamma)$ in the nonempty, meager, measure-zero locus $\bigcup_{n=2}^\infty \mathcal{Z}_n$ admits a genuine smooth ($C^\infty$) exact vacuum germ outside $\{g_{C, 0}\}$ (equivalently, with $A \ne 0$, outside $\{g_{C, A}\}$) remains open, as do higher-order Fredholm obstructions when multiple resonant eigenvalues occur simultaneously. Non-smooth ($C^k$) perturbations with non-integer scaling exponents lie outside the $C^\infty$ scope of the problem.

## Method

- **Untwisting:** Universal-cover pullback $\Psi_{f_\alpha}(v, \rho, \tilde{x}) = (v + f_\alpha(\tilde{x}), \rho, \tilde{x})$, compact-section GNC reconstruction, and Cartan's homotopy formula for the group law $T_{\alpha_2} \circ T_{\alpha_1} = T_{\alpha_1 + \alpha_2}$.
- **Smooth unique continuation:** Differentiating the exact 2D $\mu$-tracefree Ricci equation $R_{ab}^{\mathrm{tf}_\mu} = 0$ in $\rho = e^{-t}$ yields a quasilinear elliptic PDE for the scaled shear $U = \rho \hat{B}$ over the Riemannian asymptotically cylindrical Killing-orbit metric $q$ ($q^{tt} = -(F_1 - |h_1|^2)$, $q^{ta} = h_1^a$, $q^{ab} = \mu_1^{ab}$). A self-contained bundle Carleman estimate with weight $\varphi(t) = \lambda(t + e^{-t/2})$ plus Bochner $H^2$ control and a boundaryless weighted ODE Hardy inequality on $[t_0 + 1, \infty)$ eliminate all $O(|\rho|^\infty)$ differences.
- **Teichmüller genericity:** Local real-analyticity via Riesz projection in transverse-traceless slice charts, combined with a self-contained proof of $\mathcal{Z}(\lambda) \ne \mathcal{T}_{\mathfrak{g}}$ ($\lambda > \frac{1}{4}$) using collar grafting, non-resonant scattering-matrix matching, Poincaré-series first variation, and a pointwise Rellich identity on the annular cover $A_{\gamma_j}$ (avoiding reliance on the paywalled paper of Wolpert 1994).

## Files in This Package

- `README.md` — overview, method, sources, and reproduction instructions.
- `proof.md` — complete, self-contained proof with a per-statement prior-art comparison table (Section 1.3).
- `verify.py` — standalone offline exact symbolic/rational verifier (Python `fractions.Fraction` and `sympy`; zero floating-point arithmetic, zero `assert` statements, zero network access).
- `check_output.txt` — exact stdout produced by `verify.py` (551 exact checks across 7 sections).
- `log.md` — UTC-timestamped research and verification log.
- `issue_draft.md` — draft submission issue matching the Physics Commons template.

## Primary Sources

- D. Katona and J. Lucietti, *Lett. Math. Phys.* 114(1) (2024) 18, https://doi.org/10.1007/s11005-023-01761-0 (arXiv:2309.04238v2).
- J. Lucietti, *Gen. Relativ. Gravit.* 58(7) (2026) 79, https://doi.org/10.1007/s10714-026-03584-5.
- D. Katona, *Class. Quantum Grav.* 41(21) (2024) 217001, https://doi.org/10.1088/1361-6382/ad7a49 (arXiv:2403.08467v1).
- G. T. Horowitz, M. Kolanowski, and J. E. Santos, *JHEP* 2023(1) (2023) 162, https://doi.org/10.1007/JHEP01(2023)162 (arXiv:2210.02473v3).
- O. Biquard, *Math. Res. Lett.* 15(6) (2008) 1091–1099, https://doi.org/10.4310/MRL.2008.v15.n6.a2 (arXiv:0708.4346v2).
- N. De Ponti, S. Pigola, and G. Veronelli, *Int. Math. Res. Not.* 2024(16) (2024) 11910–11932, https://doi.org/10.1093/imrn/rnae147 (arXiv:2401.12367v2).
- Y. Zhou, arXiv:2611.11495v2 (and v1), https://arxiv.org/abs/2611.11495v2 (unrefereed preprint; context only, never used as a premise).
- M. Mars and G. Sánchez-Pérez, *J. Geom. Phys.* 217 (2025) 105605, https://doi.org/10.1016/j.geomphys.2025.105605 (arXiv:2501.03983v2).
- R. G. Bettiol, P. Piccione, and B. Santoro, *J. Differential Geom.* 103(2) (2016) 191–205, https://doi.org/10.4310/jdg/1463404117 (arXiv:1401.7071v3).
- M. Mukherjee, *C. R. Math.* 355(2) (2017) 216–221, https://doi.org/10.1016/j.crma.2016.11.019.
- T. Kobayashi, in *Lie Theory and Its Applications in Physics*, Springer Proc. Math. Stat. 191 (2016) 83–99, https://doi.org/10.1007/978-981-10-2636-2_6 (arXiv:1609.05986v1).
- Full bibliography (including S. A. Wolpert, *Ann. of Math.* (2) 139(2) (1994) 239–291, https://doi.org/10.2307/2946582, paywalled, not opened, cited for attribution only and never used as a premise) is in `proof.md`.

## Offline Reproduction

Requires Python 3.13.18 and SymPy 1.14.0 (with `mpmath` 1.3.0) for a byte-identical match to `check_output.txt` (line 1 prints the exact Python and SymPy versions; other Python 3.13.x patch releases differ in that header line). From a directory containing `verify.py` and `check_output.txt`, run:

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py | diff -u check_output.txt -
```

The command exits with status `0` and produces no diff (and empty stderr). Because `-I` implies `-E` and ignores `PYTHON*` environment variables, to fix `PYTHONHASHSEED` explicitly (for example, `PYTHONHASHSEED=11`), replace `-I -B` with `-B -s -P` (or `-B -s -P -O`).
