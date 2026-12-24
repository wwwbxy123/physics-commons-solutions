# PC-5814: Quantum Creation Weight of a Three-Torus Relative to a Three-Sphere

- **Problem:** `PC-5814` (`PC-005814`) — *Quantum creation weight of a three-torus relative to a three-sphere* (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-5814`)
- **Claim:** `partial result`
- **Checker verdict:** `no checking program for this problem`

## Main Results

We analyze whether quantum creation from no prior spacetime under a common Linde--Vilenkin boundary prescription can yield a regular inflating flat $T^3$ universe, compute its leading semiclassical weight relative to spherical ($S^3$) saddles at the same inflationary energy density, and determine its dependence on fillings, the Casimir spectrum, spin structures, moduli, and short-distance compactification data. Full derivations and proofs are in `proof.md`; every symbolic identity, certified Ewald constant, $5\times 5$ modular Hessian, 4D ETW-brane integral, and 5D Picard--Lindel\"of / Taylor-model interval proof is deterministically checked by `verify.py` (expected output in `check_output.txt`).

1. **Real 4D WEC No-Go and Casimir Singularity (Theorem 1):** No smooth real 4D Riemannian filling of $T^3$ satisfying the weak energy condition ($\rho_{\mathrm{matter}} \ge 0$) with $\Lambda > 0$ can glue across a totally geodesic nucleation slice ($K_{ij} = 0$), by Gauss--Codazzi together with the Schoen--Yau / Gromov--Lawson obstruction to positive scalar curvature on $T^3$. Including negative conformal Casimir energy $\rho_{\mathrm{Cas}} = -C/a^4$ ($C > 0$) gives a constant Ricci scalar $R = 12 H^2$ but an exact quartic Kretschmann singularity $K_{\mathrm{Kretsch}} = 24 H^4(1 + a_{\min}^8/a^8) = 24 H^4(1 + \csc^4(2 H \tau)) \sim \frac{3}{2}\tau^{-4}$ as $\tau \to 0^+$.
2. **Complex 4D $D^2 \times T^2$ / $\mathrm{SL}(3,\mathbb{Z})$ Fillings (Theorem 2):** Smoothness at the shrinking-cycle bolt uniquely forces $r_0 = i s \frac{4\pi}{3 H^2 P_3}$ ($s = \pm 1$) and $g_{11}(r_0) = g_{22}(r_0) = -a^2 < 0$, which causes a contour-independent Kontsevich--Segal--Witten obstruction ($\Sigma_{\mathrm{KSW}}(r_0) \ge 2\pi > \pi$; opposite-sign $q=0$ and $q=1$ Gaussian convergence exponents for every complex radial contour and both $s = \pm 1$). Retaining the smooth-bolt Gibbons--Hawking--York term shifts the renormalized finite action by an exact factor $-(d-1)$ relative to the first-order minisuperspace integral (`-2` in $d=3$, `-3` in $d=4$), matching Horowitz--Myers in all $d \ge 2$, satisfying the exact $d=3$ minisuperspace Hamilton--Jacobi PDE to all orders, and giving $|\Psi_0|^2 = \exp(-s \frac{8\pi}{27} S_{\mathrm{dS}}\det(z))$. For fermions, smooth $D^2 \times T^2$ spin fillings obey $\sigma \cdot \vec{p} \equiv 1 \pmod 2$, forbidding $\sigma = (0,0,0)$ completely.
3. **Regular 4D ETW-Brane + Casimir Saddle ($I \times T^3$ vs. $I \times S^3$ and $S^4$, Theorem 3):** With negative ETW brane tension $T_4 = -|T_4| < 0$ ($\chi = |T_4|/(2 M_P^2 H) > 0$) and $C > 0$, a unique regular bounce $I \times T^3$ exists with bounded Kretschmann scalar $K_{\mathrm{Kretsch}} \le 24 H^4(2 + 2\chi^2 + \chi^4)$ and exact action $|I_E^{\mathrm{ETW}}[T^3]| = 2(6/\pi^2)^{1/4} S_{\mathrm{dS}}^{1/4} C^{3/4} J(\chi)$, $J(\chi) = \frac{1}{3}\int_0^\chi (1+s^2)^{-3/4}\,ds$. Comparing against same-theory $I \times S^3$ ($|I_E| = S_{\mathrm{dS}}\frac{\chi}{\sqrt{1+\chi^2}}$) and $S^4$ ($|I_E| = S_{\mathrm{dS}}$), the ratio function $R(\chi) = \frac{\sqrt{1+\chi^2}}{\chi} J(\chi)$ is strictly increasing on $(\frac{1}{3}, J(\infty))$ ($J(\infty) \approx 0.874019$). Under Linde--Vilenkin weighting, $I \times T^3$ dominates over both spherical saddles iff $C < C_{\mathrm{crit}}(\chi) \in (0.56059\, S_{\mathrm{dS}}, 2.02693\, S_{\mathrm{dS}})$. Local Robin/Dirichlet/Neumann conditions on the regular ETW boundary uniquely determine a normalizable squeezed-vacuum perturbative state with $B_{\vec{n}} = \frac{\gamma-\omega_{\vec{n}}}{\gamma+\omega_{\vec{n}}} e^{-2\omega_{\vec{n}}\zeta_{\mathrm{ETW}}(\chi)}$.
4. **Casimir Spectrum, Spin Structures, and $5\times 5$ Modular Hessians (Theorem 4):** Rigorous Ewald evaluations with analytic truncation error balls certify $c_0(T,\sigma)$ across all spin-structure orbits of the cubic ($I_3$), FCC ($A_3$), and BCC ($A_3^*$) lattices ($c_0^{\mathrm{FCC}}(0) \approx 0.808651 < c_0^{\mathrm{BCC}}(0) \approx 0.809145 < c_0^{\mathrm{cubic}}(0) \approx 0.837537$). Exact $5\times 5$ analytic geodesic Hessians on $\mathrm{Sym}^+_1(3)$ prove that the cubic lattice is an **unstable Morse index-3 saddle** ($\lambda_{E_g} \approx +0.418609$, $\lambda_{T_{2g}} \approx -0.092953$), whereas FCC ($\lambda_{E_g} \approx +0.028680$, $\lambda_{T_{2g}} \approx +0.160580$) and BCC ($\lambda_{E_g} \approx +0.011723$, $\lambda_{T_{2g}} \approx +0.171995$) are strict local minima. The massless spectrum $(N_b, N_f)$ splits into three phases: $N_b > N_f$ selects $\sigma = (0,0,0)$ at the FCC lattice on unobstructed fillings; $N_b = N_f$ yields Ramond-cusp modular runaway $C \sim \frac{\pi N_b}{4 L_1} \to 0^+$; and $N_b < N_f$ yields a codimension-$1$ zero wall $C = 0$ for $\sigma \neq 0$.
5. **Smooth $C^\omega$ 5D Kaluza--Klein UV Embedding ($D^2 \times T^3$ vs. $D^2 \times S^3$ and $S^4 \times S^1_{R_0}$, Theorem 5):** Using the exact 5D-to-4D bolt identity ($-M_P^2 A_{\mathrm{cap}}^3/R_0$), a closed-form smooth radion-wall superpotential family tuning $T_4^{\mathrm{eff}} = -(1-\eta) M_P^2/R_0$, and the real-analytic even potential $V(w) = \frac{3}{2} H^2(1+w^2) + V_0(1-w^2)^2$ (for which $S^4 \times S^1_{R_0}$ at $w \equiv 1$ is exact), validated `python-flint` (`arb`) Picard--Lindel\"of / Taylor-model interval integration at exact rational benchmark $(H, V_0, C, \varepsilon, R_0^*) = (\frac{1}{500}, \frac{1}{100}, 64, \frac{1}{5}, \frac{4133}{200})$ proves existence of geodesically complete, $C^\omega$, sub-5D-Planckian ($\max K_5/M_5^4 < 0.21$, $\ell_5 < R_0^* < \min A < \ell_{\mathrm{dS}}$) saddles for both $D^2 \times T^3$ and $D^2 \times S^3$ that inflate immediately ($\ddot{a}_4(0) < 0$, $\ddot{w}(0) < 0$), with certified action hierarchy $|I_E^{(5)}[D^2 \times T^3]| \in (114.19, 114.20) \ll |I_E^{(5)}[D^2 \times S^3]| \in (2.42059\times 10^6, 2.42061\times 10^6) < S_{\mathrm{dS}} \approx 1.97392\times 10^7$ (agreeing with the 4D thin-wall ETW prediction of Theorem 3 within $4.4\%$).

**Why `partial result`:** Full 10D/11D string/M-theory moduli stabilization to a microscopic de Sitter vacuum, non-perturbative uniqueness of the Lorentzian gravitational path-integral contour and one-loop determinants, and inhomogeneous trace-anomaly backreaction remain open.

## Reproduction

Requires Python 3.13 with `sympy` (`1.14.0`) and `python-flint` (`0.9.0`). Run in a clean single-threaded isolated environment:

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  PYTHONHASHSEED=11 python3 -W error -I -B -O verify.py
```

The stdout matches `check_output.txt` byte-for-byte with zero stderr output (typical runtime ~50--65 s single-threaded).

## Files

- `README.md` — Summary of results, scope calibration, and reproduction instructions.
- `proof.md` — Complete mathematical derivations, theorems, proofs, and source audit.
- `verify.py` — Standalone offline symbolic + certified interval-arithmetic verifier (zero floats, zero `assert`s).
- `check_output.txt` — Exact deterministic output of `verify.py`.
- `log.md` — Chronological research, verification, and tool log.
- `issue_draft.md` — Ready-to-review Physics Commons submission draft.

## Primary Sources

Peer-reviewed / published sources (all verified with zero Crossref update notices):
- A. D. Linde, JCAP 10 (2004) 004, `https://arxiv.org/abs/hep-th/0408164`, `https://doi.org/10.1088/1475-7516/2004/10/004`
- A. H. Guth and A. Vilenkin, in *Open Issues in Gravitation and Cosmology*, Fundamental Theories of Physics, pp. 167--190, Springer (2026), `https://arxiv.org/abs/2508.08747`, `https://doi.org/10.1007/978-3-032-15703-4_8`
- B. Friedrich (Hassfeld) and A. Hebecker, *The Boundary Proposal*, Phys. Lett. B 856 (2024) 138946, `https://arxiv.org/abs/2403.18892`, `https://doi.org/10.1016/j.physletb.2024.138946`
- B. Friedrich (Hassfeld), A. Hebecker, and A. Westphal, JHEP 03 (2025) 196, `https://arxiv.org/abs/2411.11944`, `https://doi.org/10.1007/JHEP03(2025)196`
- B. Friedrich (Hassfeld), A. Hebecker, and J. Walcher, JHEP 02 (2024) 127, `https://arxiv.org/abs/2310.06021`, `https://doi.org/10.1007/JHEP02(2024)127`
- S. Sugimoto and Y.-k. Suzuki, JHEP 03 (2024) 165, `https://arxiv.org/abs/2312.07891`, `https://doi.org/10.1007/JHEP03(2024)165`
- B. Fornal, *Universe originating from an empty Planck-size torus*, Phys. Rev. D 114, L021303 (2026), `https://arxiv.org/abs/2603.24669`, `https://doi.org/10.1103/x381-qbm1`
- J. J. Blanco-Pillado, H. S. Ramadhan, and B. Shlaer, JCAP 01 (2012) 045, `https://arxiv.org/abs/1104.5229`, `https://doi.org/10.1088/1475-7516/2012/01/045`
- G. T. Horowitz and R. C. Myers, Phys. Rev. D 59, 026005 (1998), `https://arxiv.org/abs/hep-th/9808079`, `https://doi.org/10.1103/PhysRevD.59.026005`
- M. Kontsevich and G. Segal, Q. J. Math. 72 (2021) 673--699, `https://arxiv.org/abs/2105.10161`, `https://doi.org/10.1093/qmath/haab027`
- E. Witten, Nucl. Phys. B 195 (1982) 481--492, `https://doi.org/10.1016/0550-3213(82)90007-4`
- J. B. Hartle and S. W. Hawking, Phys. Rev. D 28 (1983) 2960--2975, `https://doi.org/10.1103/PhysRevD.28.2960`
- A. Vilenkin, Phys. Rev. D 30 (1984) 509--511, `https://doi.org/10.1103/PhysRevD.30.509`
- Ya. B. Zeldovich and A. A. Starobinsky, Sov. Astron. Lett. 10 (1984) 135 (cited via Guth and Vilenkin 2026)
- R. Schoen and S.-T. Yau, Ann. Math. 110 (1979) 127, `https://doi.org/10.2307/1971247`
- M. Gromov and H. B. Lawson, Ann. Math. 111 (1980) 209--230, `https://doi.org/10.2307/1971198`

Unrefereed preprints analyzed (never used as unconditional premises):
- E. Witten, *A Note On Complex Spacetime Metrics*, `https://arxiv.org/abs/2111.06514` (`2111.06514v2`)
- V. Godet, *Möbius randomness in the Hartle-Hawking state*, `https://arxiv.org/abs/2505.03068` (`2505.03068v2`)
- V. Godet, *Inflation and topology from the no-boundary state*, `https://arxiv.org/abs/2605.05317` (`2605.05317v2`)
