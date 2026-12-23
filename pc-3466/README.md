# PC-3466: Durkee–Reall Instability Conjecture in All Dimensions $D \ge 4$

- **Problem:** PC-3466 (`PC-003466`) — <https://openrsi.foundation/openrsi-physics/#commons/p/PC-3466>
- **Claim:** Full solution (purely analytical, self-contained; `verification: expert`, no official checking program)
- **Answer:** **Yes.**

## Result Summary

For every smooth circular stationary asymptotically flat extremal vacuum black hole in any spacetime dimension $D \ge 4$ (both even and odd) satisfying Definition 1.1 of `proof.md` (compact horizon section with finitely many components $q \ge 1$, $n \ge 0$ commuting axial Killing fields, circular metric with $d\phi^I + N^I(x)\,dt$, and a Durkee–Reall $\mathrm{AdS}_2$ near-horizon fibration), if the Durkee–Reall gravitational horizon operator $\mathcal{O}^{(2)}$ admits a nonzero smooth symmetric trace-free eigenmode $Y$ with eigenvalue $\lambda < -1/4$ and axial Fourier labels $m = (m_1, \dots, m_n) \in \mathbb{Z}^n$ satisfying $\sum_{I=1}^n m_I N^I(x) = 0$ everywhere, then **Theorem 1.2** establishes:

1. **Negative-canonical-energy exterior perturbation:** There exists a smooth, real-valued, $H_m$-invariant linearized vacuum solution $\gamma_{ab}$ (in de Donder gauge, in the real $\pm m$ Fourier sector) launched from smooth compactly supported initial data on a spacelike Cauchy surface $\Sigma_{\mathrm{init}}$ of the exterior (hence of finite energy in every weighted Sobolev norm, with vanishing linearized ADM charges), extending smoothly across the future event horizon $\mathscr{H}^+$ to an open neighborhood of $\{t_{\mathrm{cap}} \ge 0\} \cap (\mathcal{M}_{\mathrm{ext}} \cup \mathscr{H}^+)$, with canonical energy $\mathcal{E}_0 = W_{\Sigma_1}(\gamma, \pounds_t \gamma) < 0$.
2. **All-dimensional radiation field and exact flux law:** In a gauge $\hat\gamma = \gamma + \pounds_{\chi_H X_H} g$ (linearized Gaussian null coordinate gauge near $\mathscr{H}^+$ with $\delta\vartheta = \delta\epsilon = 0$ to the future of $\Sigma_1$, and de Donder gauge for $r \ge R_0$), the rescaled perturbation $\psi_{\mu\nu} = r^{(D-2)/2}\bar{\hat\gamma}_{\mu\nu}$ admits a smooth radiation field $\Psi_{\mu\nu} \in C^\infty([s_0, \infty) \times S^{D-2})$ with $\ell_0^\mu \Psi_{\mu\nu} = 0$, and along a $t^a$-equivariant, $U(1)^n$-invariant hyperboloidal foliation $\mathscr{S}(\tau)$ ($\tau \ge 1$) the modified canonical energy obeys
   $$\bar{\mathcal{E}}(\hat\gamma, \mathscr{S}(\tau)) = \mathcal{E}_0 - \frac{1}{4\pi}\int_{\mathscr{H}_{1,\tau}} \delta\sigma_{AB}\delta\sigma^{AB}\,dv\,d\mathrm{vol}_{\mu_0} - \frac{1}{16\pi}\int_{s_0}^{\tau + K_0}\int_{S^{D-2}} \partial_u \hat\Psi_{AB}\partial_u \hat\Psi^{AB}\,du\,d\omega \le \mathcal{E}_0 < 0.$$
3. **Failure to settle to a stationary linearized solution modulo gauge:** Along $\mathscr{S}(\tau)$, the perturbation cannot settle to a stationary linearized solution modulo gauge, even along a subsequence $\tau_k \to \infty$, in both a fixed-gauge formulation (Theorem 1.2(3a)) and a gauge-transformed formulation (Theorem 1.2(3b), Definition 6.3), using the weighted hyperboloidal norms $\mathcal{X}_0, \mathcal{X}_1$ of `proof.md` Eqs. (5.9)–(5.10).

**Corollary 1.3** applies Theorem 1.2 to all odd-dimensional asymptotically flat cohomogeneity-1 extremal Myers–Perry black holes $D = 2N + 3 \ge 7$ ($N \ge 2$), giving linearly unstable compactly supported perturbations at $\kappa^* = 1 + \lfloor N/2 \rfloor$ with eigenvalue $\lambda(\kappa^*) = -\lfloor N/2 \rfloor / (2\lfloor N/2 \rfloor + 1) \le -1/3 < -1/4$ in both the axisymmetric sector $m = (0, \dots, 0)$ and the nonzero axial sector $m = (\kappa^*, -\kappa^*, 0, \dots, 0)$ (exact values for $D = 5, 7, \dots, 23$ in Table 1). For $D = 5$ ($N = 1$), all $\sum_I m_I = 0$ eigenvalues of $\mathcal{O}^{(2)}$ are nonnegative.

**Scope limits (not claimed):** As in Hollands–Wald (2013) and Hollands–Ishibashi (2015, Remark 1 after Theorem 3), Theorem 1.2 proves linearized non-convergence in the canonical-energy sense; it does not establish exponential growth, rule out purely oscillatory asymptotic behavior, or prove nonlinear instability. Asymptotic Lorentz boosts in Theorem 1.2(3b) shift the linearized ADM momentum and are treated separately in Remark 6.4 (they are already covered in part 3(a) via $\xi_k = [t, X_k]$).

## Method Overview

- **Section 2 (Symmetry and slices):** Deduces $K_\alpha = t^a + \Omega_\alpha^I \phi_I^a$ and $\sum_I m_I \Omega_\alpha^I = \sum_I m_I k_\alpha^I = 0$ from $\sum_I m_I N^I = 0$; constructs $U(1)^n$-equivariant asymptotic coordinates via the Killing second-derivative identity and Haar averaging; glues the near-horizon Poincaré slice to a Cauchy surface $\Sigma_{\mathrm{init}}$ and a horizon-crossing slice $\Sigma_1$ without inverting $g_{IJ}$ at rotation axes.
- **Section 3 (Hertz map and near-horizon $\mathcal{E} < 0$):** Derives the exact inhomogeneous Teukolsky identity and covariant Hertz map directly from the Penrose wave equation (retaining the perturbed-null-frame term $-h_{00}\Phi^S_{ij}$, the $2\Phi_{ikjl}\Omega_{kl}$ term, the trace-free $S_{00}$-derivative terms, and the $L^4$ horizon inner-product weight); proves the exact fiber-integrated symplectic current identity via $\mathrm{AdS}_2$ dilation invariance and Cauchy-jet independence; constructs a compactly supported real near-horizon solution with $\mathcal{E} = -1$ via $\mathrm{AdS}_2$ intertwining for $\lambda < -1/4$.
- **Section 4 (Uniform constraint correction):** Proves a self-contained weighted Friedrichs–Poincaré estimate on $(\ker \Phi \mathcal{C}_0^*)^\perp$ and rescaled-ball interior regularity for the mixed-order $(2, 1)$ constraint adjoint, avoiding loss of uniformity under near-horizon symmetry enhancement by pairing $D(D + 1)/2 + 1$ disjointly supported dilation translates against $\mathfrak{k}_0 = \ker(\Phi \mathcal{C}_0^*)$ ($\dim \mathfrak{k}_0 \le D(D + 1)/2$). Evolves the corrected data in de Donder gauge to obtain $\mathcal{E}_0 \le -\varepsilon/2 < 0$.
- **Section 5 (Odd- and even-$D$ null infinity without smooth conformal $\mathscr{I}^+$):** Replaces the even-$D$ smooth conformal compactification by a one-step optical correction $u = t - r - \phi(r, \theta)$ rendering the stationary background conformal metric $\tilde g = \Omega^2 g$ Lipschitz in $\Omega = 1/r$ up to $\Omega = 0$ from standard asymptotic flatness alone, factoring out the (possibly half-integer) power $\Omega^{(D-2)/2}$ once. Truncated-trapezoid energy estimates commuted with $\partial_u$ and spherical rotations $Z_{ij}$ yield $\Psi_{\mu\nu} \in C^\infty$, and finite-radius Stokes identities along $r = 1/\delta_k \to \infty$ yield the exact flux law. An $\Omega^{1/2}$ weight in $\mathcal{X}_0$ accommodates $D = 5$ stationary $O(r^{-2})$ perturbations.
- **Section 6 (Gauge invariance and MOTS zero mode):** Handles the extremal MOTS zero mode $X^\rho|_{\mathscr{H}^+_\alpha} = c_\alpha L_\alpha^2$ (via integration by parts on closed $\mathscr{B}_\alpha$), per-component horizon angular-momentum conservation, asymptotic translations and rotations, $D = 4$ stationary BMS supertranslations, and radiative-order gauge fields $\Omega^p \zeta^\mu$ (without requiring $\Box_g X_{\mathrm{rad}} = 0$).
- **Section 7 (Concrete odd-$D$ example):** Verifies Definition 1.1 and exhibits the explicit eigenvector of the Durkee–Reall $6 \times 6$ scalar-mode matrix and explicit $m = 0$ and $m \neq 0$ harmonics on $\mathbb{CP}^N$ for all odd $D = 2N + 3 \ge 7$, plus the $D = 5$ nonnegativity check.

## Package Contents

- `proof.md` — Complete, self-contained analytical proof (Sections 1–8).
- `verify.py` — Standalone, offline exact symbolic and rational verification script (8 suites; Python stdlib `fractions.Fraction` + `sympy`, zero floats, zero `assert` statements, zero randomness, zero external I/O).
- `check_output.txt` — Exact captured stdout from running `verify.py` in a clean directory (byte-identical under `-I -B` and `-I -B -O`; `ALL 8 SUITES PASSED (2789 exact checks)`).
- `log.md` — Timestamped (UTC) work log of literature checks, derivations, dead ends, fixes, and verification runs.
- `issue_draft.md` — Draft Physics Commons solution issue with placeholder fields and unchecked consent boxes.
- `README.md` — This file.

## Reproduction

The proof in `proof.md` does not depend on any computer-assisted numerical enclosure. `verify.py` provides independent `[ALGEBRAIC-IDENTITY]` checks (confirming signs, prefactors, determinants, and cancellations proved in `proof.md`) and `[CONSISTENCY]` checks (testing concrete exact metrics, including 4D NHEK, 5D unequal-spin and cohomogeneity-1 NHMP, 4D Schwarzschild, and 7D cohomogeneity-1 NHMP with $m = (2, -2, 0)$ over $\mathbb{Q}(i, \sqrt{2})$, plus negative checks).

Requirements: Python 3.10+ (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0). No network access or extra data files are needed. Run from a directory containing `verify.py` (single thread, roughly 40–75 seconds per run):

```bash
python -I -B verify.py
python -I -B -O verify.py
```

Both commands exit with status `0`, emit empty stderr, and produce output byte-identical to `check_output.txt` (11 lines, 1192 bytes, ending with `ALL 8 SUITES PASSED (2789 exact checks)`).

## Sources Used

Full bibliographic entries with DOIs and arXiv versions appear in Section 8 of `proof.md`:

- [DR11] M. Durkee and H. S. Reall, Phys. Rev. D 83, 104044 (2011), <https://arxiv.org/abs/1012.4805> (v3)
- [DR10] M. Durkee and H. S. Reall, Class. Quantum Grav. 28, 035011 (2011), <https://arxiv.org/abs/1009.0015> (v2)
- [HI15] S. Hollands and A. Ishibashi, Commun. Math. Phys. 339, 949–1002 (2015), <https://arxiv.org/abs/1408.0801> (v2)
- [HW13] S. Hollands and R. M. Wald, Commun. Math. Phys. 321, 629–680 (2013), <https://arxiv.org/abs/1201.0463> (v4)
- [HI05] S. Hollands and A. Ishibashi, J. Math. Phys. 46, 022503 (2005), <https://arxiv.org/abs/gr-qc/0304054> (v2)
- [HW04] S. Hollands and R. M. Wald, Class. Quantum Grav. 21, 5139–5146 (2004), <https://arxiv.org/abs/gr-qc/0407014> (v1; abstract inspected)
- [BC07] R. Beig and P. T. Chruściel, Class. Quantum Grav. 24, 867–874 (2007), <https://arxiv.org/abs/gr-qc/0612012> (v2; abstract inspected)
- [TKS11] K. Tanabe, S. Kinoshita, and T. Shiromizu, Phys. Rev. D 84, 044055 (2011), <https://arxiv.org/abs/1104.0303> (v2)
- [G12] M. Godazgar, Class. Quantum Grav. 29, 055008 (2012), <https://arxiv.org/abs/1110.5779> (v1)
- [PW15] K. Prabhu and R. M. Wald, Commun. Math. Phys. 340, 253–290 (2015), <https://arxiv.org/abs/1501.02522> (v2)
- [KO95] D. Kennefick and N. Ó Murchadha, Class. Quantum Grav. 12, 149–158 (1995), <https://arxiv.org/abs/gr-qc/9311012> (v1)
