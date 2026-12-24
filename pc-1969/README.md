# PC-1969: Causality and Parametric Planck-Scale Separation in Five-Dimensional Induced Gravity

This release provides a self-contained partial resolution of **PC-1969 (`PC-001969`)** (https://openrsi.foundation/openrsi-physics/#commons/p/PC-1969): deriving exact five-dimensional geometric, thick-brane regularization, and dispersive causality obstructions against parametric Planck-scale separation $M_4 / M_5 \gg 1$ in a controlled five-dimensional Dvali--Gabadadze--Porrati (DGP) effective field theory ($r_c \equiv M_4^2 / (2 M_5^3) \gg L_{\mathrm{cut}} = M_*^{-1}$), going beyond both the decoupling limit (Adams et al., 2006) and pure-tension thin branes (Hinterbichler, Nicolis, and Porrati, 2009).

## Summary of Results (`Claim: partial result`)

1. **Smooth Thick-Brane Bulk-Regularization Trichotomy (Theorem 1):** Directly resolving the problem's entry point for arbitrary finite brane thickness $\ell_b \ll r_c$:
   - *Isotropic covariant scalar-tensor regularizations* ($\Omega(\Phi) R^{(5)}$): the exact 5D Einstein-frame transverse null-geodesic identity $\int R^{(E)}_{MN} k^M k^N d\lambda = [-3 E e^{-A} A']_{-\infty}^{+\infty} - 12 E \int (\frac{d}{dz} e^{-A/2})^2 dz$ proves strict ANEC violation on every nontrivial asymptotically 5D Minkowski thick brane (with an explicit quantitative Cauchy--Schwarz deficit bound) and a sharp NEC concavity dichotomy (zero localization vs. finite-volume Randall--Sundrum vs. runaway).
   - *Anisotropic covariant 5D Horndeski domain walls* ($-c_4(\Phi) G^{(5)MN}\partial_M\Phi\partial_N\Phi$): the exact spin-2 bulk speed squared $c_y^2(y) = (M_5^3 - f(y))/(M_5^3 + f(y))$ forces the exact stability ceiling $r_c \le \ell_b / 2$.
   - *Effective anisotropic kinetic regularizations* ($[M_5^3(-\partial_t^2 + \nabla_{\mathbf{x}}^2 + \partial_y^2) + f(y)(-\partial_t^2 + c^2\nabla_{\mathbf{x}}^2)]\pi = J$, $f \ge 0$, $\int f = M_4^2$, $c > 1$): unconditionally stable by generalized Sturm--Liouville positivity, yet preserving strict superluminality both in the exact front speed $v_{\max}^2 \ge c^2 - (c^2 - 1)/(1 + 2 r_c/\ell_b) > 1$ (and box quasi-normal resonance tower at $\mathrm{Re}\,\omega_n^{\mathrm{QNM}} \approx n\pi E_b$, $E_b = (2 r_c \ell_b)^{-1/2}$) and uniformly throughout the IR DGP regime via an exact rank-one Sherman--Morrison Lippmann--Schwinger bound.
2. **Exact 5D Gauss--Israel Master Equation and Flat-Brane Bulk-Shockwave Shapiro Time Advance (Theorem 2):** Combining the exact 5D Gauss constraint with the trace of the Israel--DGP junction condition yields $3 m K - K^2 + K_{\mu\nu} K^{\mu\nu} = T^{(4)}/M_4^2 + 2 T^{(5)}_{nn}/M_5^3$ ($m = 1/r_c$). On a flat, zero-tension, normal-branch, asymptotically 5D Minkowski brane ($T^{(4)}_{\mu\nu} \equiv 0$) sourced by a smooth compactly supported positive-energy bulk null beam ($T^{(5)}_{uu} \ge 0$ in $y \in [z_{\min}, z_{\max}] \subset (0,\infty)$), every 5D bulk/brane null geodesic suffers a strict Shapiro delay ($H > 0$ everywhere by Hopf's lemma), while the leading-eikonal coupled $8 \times 8$ linearized 5D Einstein + Israel--DGP system in 5D de Donder gauge (and its bulk diffeomorphism to Gaussian normal gauge preserving $\delta\gamma_{22}$) splits the scalar mode onto $D_\pi(k) = [3m(k^2 + m\sqrt{k^2}) + 8 K_0 k_v^2]^{-1}$. We prove unconditionally (by an exact sum-of-positive-terms identity) that the frozen-coefficient nonlocal dispersion equation $P(\omega, \mathbf{k}) = 0$ has zero unstable poles in $\mathrm{Im}\,\omega > 0$ for all $0 < K_0 < \frac{3}{2}m$, and produces a macroscopic, resolvable asymptotic Shapiro time advance $\Delta v_\pi(0) = \frac{2 P_u}{\pi M_4^2} I_\pi(m z_0) < 0$ for all $m z_0 < \varepsilon_* = 0.5166555568563478848844980 \pm 2.78\times 10^{-26}$ (uniqueness proved analytically via monotonicity + Jensen's inequality). Even at probe momenta $k_v = \eta E_b$ strictly below both $M_*$ and $E_b = \sqrt{m M_*/2}$, the resolvable phase advance grows as $|\Delta\phi| = \Theta(\sqrt{r_c M_*}) \gg 1$ with all subleading eikonal ratios vanishing parametrically (explicit certified witnesses for $r_c M_* \in \{10^{12}, 10^{16}, 10^{20}\}$), closing the entire weak-field 5D DGP EFT regime $r_c M_* \gg 1$.
3. **Full 5D Schwarzschild--FRW Obstruction Beyond Pure Tension (Theorem 3):** Proves an exact static-brane positive-energy subluminality no-go ($f < 1/\sqrt{2} \implies c_\pi^2 < 1$ when $\rho \ge 0$ and $X > 2 f$), derives exact dynamical closed-FRW superluminality $c_\pi^2 - 1 = \frac{2(4 M_4^2\mu - (\rho+p)a^4)}{3 M_4^2(ma - 2S)^2 a^2}$ for general DEC matter ($w \in [-1, 1]$), and certifies the exact vacuum ($\rho = p = 0$) exterior trajectory duration $m T_{\mathrm{ext}} \approx 2$ and integrated time advance $m\Delta\tau_{\mathrm{adv}} > 8/(3 X^2)$ at $X = 10, 100$.
4. **K\"{a}ll\'{e}n--Lehmann, IR-Finite 1PM Eikonal, Dispersive Cutoff, and Species Scale (Theorem 4):** Derives the exact unit-normalized DGP spectral density, certifies the strictly positive IR-finite 1PM eikonal phase shift, computes the exact IR-improved forward positivity cutoff $E < (622080\pi^2 C_2)^{1/8}(m\Lambda_3^3)^{1/4}$ (diagnosing the weakly coupled window $m \ll M_* \ll M_{\mathrm{disp}}$ closed by Theorem 2), and links $r_c M_* = \frac{c_N N}{32\pi^2}(M_*/M_5)^3$ to brane species-scale bounds.

## Files

- `proof.md`: Complete, self-contained mathematical derivations of Theorems 1--4, scope boundary, and 20 verified peer-reviewed references.
- `verify.py`: Standalone offline verification script (`268` exact symbolic/rational and `arb`/`acb` ball-arithmetic checks; zero uncertified floats, zero `assert` statements, zero external I/O).
- `check_output.txt`: Exact deterministic stdout of `verify.py` (byte-identical across 4 isolated single-threaded replays with `0 B` stderr).
- `log.md`: Research, literature audit, derivation, and verification log.
- `issue_draft.md`: Submission draft formatted for the Physics Commons solution issue template.

## Reproduction

Requires Python 3.13 with `sympy` (1.14.0) and `python-flint` (0.9.0). From any clean working directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B path/to/verify.py
```

Expected final line: `ALL 268 CHECKS PASSED.` (runtime ~15 s on 1 CPU thread, `< 200 MB` RAM).
