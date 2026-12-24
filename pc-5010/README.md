# PC-5010: Sharpened Electric and Magnetic Axion Weak Gravity Bounds under Strong Saxion Forces

- **Problem:** PC-5010 (`PC-005010`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-5010
- **Claim:** `partial result` (no official checking program; expert verification)
- **Status of result:** Complete, self-contained proofs of 18 theorems and propositions inside classical two-derivative EFT, 4D GR, Kähler geometry, and PDEs, paired with an explicitly conjectural quantum-gravity formulation (Conjecture 1). A UV-complete proof of the quantum-gravity conjecture itself remains open.

## Summary of Results

1. **Three candidate formulations and linearized/Kähler structure (Sections 1–2):** In classical two-derivative Einstein–axion–saxion EFT with arbitrary off-diagonal kinetic mixing $M_{ia}(\phi)$, we distinguish:
   - **(I) Local gradient (RFC) bounds:** $f_q S_q \le M_P/\mu_S$ (from the complex-action instanton bound $\lVert dS \rVert_{\mathcal{G}} \le \lVert d\Theta \rVert_{\mathcal{G}}$) and $T_w/(2\pi f_w) \le M_P/\mu_T$, using the Schur-complement metrics $G^{\mathrm{Sch}}$ and $f^{\mathrm{Sch}}$ (Propositions 2.1–2.2).
   - **(II) Integrated optical-distance (eikonal) bounds:** $S_q \le S_0 + d^{\mathrm{el}}_q(\phi, \Sigma_e)$ and $T_w \le T_0 + d^{\mathrm{mag}}_w(\phi, \Sigma_m)$, conditional on boundary data $S_0, T_0$ (indispensable because $c_{\mathrm{grav}} = 0$ for $p = 0$ and $p = D - 2$).
   - **(III) Naive local kinetic-coupling bounds:** $f_q S_q \le M_P/\alpha_q$ and $T_w/(2\pi f_w) \le M_P/\alpha_w$.
   Proposition 2.3 proves exact BPS saturation for 4D $\mathcal{N} = 1$ shift-symmetric $K(s, z, \bar{z})$ (including $M_{ia} \neq 0$ and holomorphic prefactors $A(z)$), product/ratio identities, and non-homogeneous Cauchy–Schwarz ceilings.

2. **Optical-distance comparison and nonlinear electric saddles (Section 3):** Theorem 3.1 proves (I) $\Rightarrow$ (II) (including species envelopes), optical-length reciprocity, and unified $(\alpha, \eta)$ comparison bounds. Proposition 3.2 certifies $c_{\mathrm{WH}} < c_{\mathrm{cored}} < c_{\mathrm{ext}}$ on $(0, \alpha_c)$ via Jordan's inequality (under the excised-core GHY prescription of [HRR16]) with $C^1$ (non-$C^2$) matching at $\alpha_c = \sqrt{(D-2)/(D-1)}$. Proposition 3.3 constructs exact multi-center non-Kähler extremal instantons ($M_{ia} = 0$, collinear $k_A > 0$) with $I_{\mathrm{int}} = 0$. Theorem 3.4 proves $SO(D)$-symmetric, $V = 0$, $M_{ia} = 0$ Euclidean wormhole proper-time bounds: a Sturm-comparison bound for $\nabla^2 \ln f_q \le 0$, $\Delta\tau < \pi\sqrt{p/2}\,M_P$ for all compact segments in homogeneous degree-$p$ Kähler potentials (with $p = 3$ radial-ray rigidity), and a sharp power-law bound with `arb`-certified $g_{\max} = 1/\sinh t_* \in [1.25499742511384214919, 1.25499742511384214920]$.

3. **Exact 4D nonlinear codimension-2 strings and RG flow (Section 4):** For static $\mathrm{ISO}(1,1)\times SO(2)$ 4D strings with $V = 0$ exterior and zero radial axion current ($J_a^u = 0$), Theorem 4.1 proves $\beta^2 - b^2 = \mathcal{F}_w/(8\pi^2 M_P^2)$, two-sided static-GR existence bounds, and a Komar–Pohozaev interior-core criterion at the core boundary $R_0 = e^{B(0)}$ ($\mathcal{F}_w(R_0) \ge 0$ for smooth pure-scalar cores with $V \ge 0$, $V(R_0) = 0$, and $T_{\mathrm{BY}}(R_0) \le 2\pi M_P^2$; $\mathcal{F}_w(R_0) < 0$ when transverse magnetic flux dominates with $V(R_0) = \mathcal{B}_z(R_0) = 0$ and $\beta_0 \ge 0$). Theorem 4.2 derives the exact finite-radius gravitational radial Hamilton–Jacobi RG PDE (restoring axion winding and $M_{ia}$ to the $f_w = 0$ near-brane constraint of [BBvN10]), proves $\mathcal{F}_w > 0$ along $c > 0$ characteristics whenever $T_{\mathrm{BY}} \le 2\pi M_P^2$, exhibits an exact decoupled-saxion solution flipping sign at $W_* = \mu_0/(2\pi f)$ where $T_{\mathrm{BY}} > 2\pi M_P^2$, and computes the test-string probe force $2\pi\varepsilon M_P^2 c(1+\beta)$. Theorem 4.3 proves that the flat-space Lax–Oleinik RG flow preserves global (I) on arbitrary (possibly incomplete) $\mathcal{M}$, solves the exponential-dilaton flow in closed form for all $c_0 \ge 0$, and proves exact two-way sign reversal of local (I) at $s_{\mathrm{cr}}(\phi_*)$. Proposition 4.4 gives exact multi-center non-Kähler extremal 4D strings ($V = 0$) for collinear $k_A > 0$ windings.

4. **Explicit Calabi–Yau tests and BBHL corrections (Section 5):** All results are exact for the stated tree-level (or $\mathcal{O}(\alpha'^3)$ BBHL-truncated) Kähler potentials. Theorem 5.1 treats arbitrary-$n$ diagonal blow-up Swiss-cheese models (exact $\cosh^2$ warped-product metric, all-$x$ rational $\mu, \alpha$, $4:2:1:1$ limit, exit scales, and full-multi-modulus $g_{\max}$ wormhole bound). Proposition 5.2 covers the CMS 3-axion model and its index-3 toric-lattice condition. Theorem 5.3 treats $\mathbb{P}^4_{[1,1,1,6,9]}[18]$: corrects [Ree25, Eq. (121) / JHEP Eq. (5.41)] to $\sqrt{3s/(s^2+4s+1)}\,M_P$, disproves (III) parametrically on both electric and magnetic sides (conditional on the BPS calibration lower bound), and proves the strict calibration gap $d^{\mathrm{mag}}_{(1,-2)}(\phi, \Sigma_{(1,-2)}) \ge \frac{2+s}{1+2s} T_{(1,-2)}$ to $\Sigma_{(1,-2)} = \{T_{(1,-2)} \to 0\}$. Proposition 5.4 treats GHMMR ($SU(2)$ walls) and GMSV phase II (SCFT and flop walls) as 4D $K = -2\ln\mathcal{V}$ benchmarks. Theorem 5.5 treats general-$h^{1,1}$ $\mathcal{O}(\alpha'^3)$ BBHL corrections, including $p = 3 \to 4$ ceiling shifts, universal RFC violation for uncorrected $T_w^{(0)}$ when $\hat{\xi} > 0$, and selective-stabilization splitting.

5. **Assumptions and obstructions outside BPS (Section 6):** Proposition 6.1 gives exact identities for zero-binding BPS+anti-BPS pairs, Loewner-order non-Kähler $G$–$f$ misalignment, and non-holomorphic shifts. Proposition 6.2 analyzes 4D Yukawa screening ($\chi_1(x) = x K_1(x)$ vs $\chi_2(x) = \frac{1}{2} x^2 K_2(x)$) and its $(\rho_1, \rho_2)$ window where $I_{\mathrm{int}} > 0$ yet $\partial_\rho I_{\mathrm{int}} > 0$.

## Package Contents

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proofs, prior-art comparison table (Section 1.3), and verified bibliography.
- `verify.py` — standalone offline exact/interval verification script (`fractions`, `sympy`, `python-flint`; zero float literals, zero `float()` calls, zero `assert` statements).
- `check_output.txt` — exact stdout produced by `verify.py` (`ALL 660 CHECKS PASSED.`, 2,501 bytes, byte-identical with 0-byte stderr across four isolated single-threaded replays).
- `log.md` — sanitized UTC-timestamped research and verification log.
- `issue_draft.md` — submission issue draft for `OpenRSI-Foundation/physics-commons` (with explicit placeholders left to be filled before posting and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested on 3.13.18), `sympy` (1.14.0, with `mpmath` 1.3.0), and `python-flint` (0.9.0). No network access or external data files are used. From a directory containing `verify.py`, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare stdout directly against `check_output.txt` (expected final line: `ALL 660 CHECKS PASSED.`).

## Sources

Full verbatim citations, DOIs, and arXiv versions for all 26 directly opened sources (22 published papers and 4 unrefereed preprints cited only for comparison, never as premises), together with 3 separately listed classic pre-arXiv works cited solely via bibliographies (not directly opened, not used as premises), are given in the References section of `proof.md` and in `issue_draft.md`.
