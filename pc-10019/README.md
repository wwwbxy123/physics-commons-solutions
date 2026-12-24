# PC-10019: Sharpened Distance Bound for Scalar Fields with a Potential

- **Problem:** PC-10019 (`PC-010019`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-10019
- **Claim:** `partial result`
- **Verification mode:** Expert review (no external checking program); all algebraic identities, convex-hull polytope vertex bounds, exhaustive flux-subset KKT classifications, rational Routh–Hurwitz stability certificates, and scaling-wall derivations are verified offline by `verify.py`.

## Result Summary

For the $d \ge 4$ Einstein-frame gravity–scalar action with a nonconstant scalar potential $V(\phi)$, this package proves four exact theorems and two structural propositions (detailed in `proof.md`):

1. **Warped-cusp geodesic distance and multi-exponential gradient flows (Theorem I, Propositions 2.1–2.2):** Proves $\Delta_{\mathcal{M}}(p_0, (\phi, [\theta])) = \|\phi\|_2(1 + o(1))$ on asymptotically warped periodic cusps (with $O(1)$ error when metric perturbations are radially integrable), exact unwrapped-cover asymptotics on $\widetilde{\mathcal{M}}$, and global convergence $\|\phi(t)/\log t - w_*\|_G \le C(\log t)^{-1/2}$ (with $L_{\mathrm{arc}}/\Delta_{\mathrm{geo}} \to 1$) for every positive multi-exponential gradient flow $\dot\phi = -G^{-1}\nabla V$, together with convex-hull, potential-induced mass-shift, and iterated toroidal reduction corollaries. Also proves two sharp obstructions for $r \ge 2$: (i) an EFT-valid oscillating trajectory with envelope rate $1/\sqrt{d-2}$ where every fixed tower violates the bound, and (ii) a 2D family obeying $\|\nabla V_{\mathrm{tot}}\|/V_{\mathrm{tot}} \ge 2/\sqrt{d-2}$ everywhere while $\max_A \zeta_A \cdot \hat u_* = \frac{\cos\alpha}{\sqrt{d-2}} < \frac{1}{\sqrt{d-2}}$.
2. **Complete 4D Type IIB $(S, U, T)$ and Type IIA $(S, T)$ flux classifications (Theorem II, Propositions 3.1–3.2):** Proves exact 4-square and 8-square $+\frac{4}{3}N_{\mathrm{flux}}$ GKP identities, uniform boundedness of all stabilized axion minima across all 24 nonzero $(k_h, k_f)$ flux classes, exact polytope certification of $\lambda_{\mathrm{geo}} \ge 1/\sqrt{2}$ on the geometric subcone (using only $\{\mathrm{F1}, \mathrm{KK}_B\}$) and full positive octant, exhaustive 255-subset 3D and frozen-$\tau$ 2D Type IIB classifications (all 8 positive-octant 3D rays satisfy $|\gamma_{\mathrm{gf}}|^2 \ge 6$, $\lambda_{\mathrm{geo}}^2 \ge 1/2$, and $H \ll \mu_{\min}$, eliminating the frozen-$\tau$ $(f_2, h_0)$ accelerating loophole), ISD-valley residual runaways, and 63-subset Type IIA + $O6$-plane classifications. Gives two closed-form 4-flux $(S, U)$-stabilized integer families (non-ISD and ISD) and an exact 2-field BBHL $\alpha'$ identity with $O(\varepsilon^2)$ cancellation.
3. **Global Lyapunov stability and sharp counterexamples to non-geodesic, potential-weighted, and unwrapped-cover variants (Theorem III, Proposition 4.1):** Constructs an explicit radially unbounded global Lyapunov function $L(x, P)$ in all $d \ge 4$ with $dL/dN = -(d-1)(x - x_*)^2/(1 + P)$ proving global convergence to the hyperbolic axion–saxion scaling attractor and exact formulas for $\lambda_{\mathrm{geo}}$, $\lambda_{\mathrm{arc}}$, and $\lambda_V$. Exhibits 7 strictly hyperbolically stable 4D Type IIB scaling attractors (including a fully controlled BBHL $\tau^{-9/2}$ attractor with $\rho^{1/4} \ll m_{\mathrm{KK}} \ll M_s = \Lambda_{\mathrm{sp}}$ and an 8D coupled 6-field $(f_4, h_0)$ system), all certified over $\mathbb{Q}$ via exact Routh–Hurwitz minors, satisfying $\lambda_V < \lambda_{\mathrm{arc}} < 1/\sqrt{2} \le \lambda_{\mathrm{geo}} = \lambda_{\mathrm{cover}}$ (and showing $\inf \lambda_{\mathrm{arc}} = 0$ across controlled $L$-loop potentials). Exhibits an explicit Type IIA unwrapped-cover counterexample ($\lambda_{\mathrm{cover}} \to \sqrt{8/21} < 1/\sqrt{2}$) under $H \ll m_{\mathrm{KK}}, |V|^{1/4} \ll \Lambda_{\mathrm{sp}}$ and proves the three conditions that close it (dynamicality, discrete gauge quotient, or $|V|^{1/4} \lesssim m_{\mathrm{KK}}$).
4. **Warped codimension-1 scaling walls with potentials (Theorem IV):** Re-derives self-containedly the unified $(X, \beta)$ background, exact 2-modulus metric $ds^2 = K_R(d\log R)^2 + 4\beta d\chi^2$ (with compensator vanishing), and two-sided Rayleigh-quotient KK bracket for all $d \ge 4$, $\gamma \ge 0$; derives the exact inherited-tower rate rescuing $\gamma < 2/\sqrt{d-1}$ for all $1 \le n \le (d-2)(d-1)$ (including $\mathrm{AdS}_{d+1+n}$ on $T^n$); and analyzes the first-order detuned-brane potential $V_d(R, \chi)$, verifying $\lambda_{\mathrm{geo}} \ge 1/\sqrt{d-2}$ for both $p \in (0, 2)$ and $p < 0$ (via KK modes up to $\gamma_\times = 2d/\sqrt{d-1}$, including 9D Type I' with $\lambda_W^2 = 81/224 > 1/7$, and winding or inherited KK towers above $\gamma_\times$).

### Open Scope

The full nonperturbative quantum-gravity conjecture across arbitrary EFTs without asymptotic exponential structure, arbitrary multi-modulus Calabi–Yau/F-theory compactifications away from LCS, full nonlinear backreaction of detuned non-BPS scaling walls, and general unboundedly negative potentials remains open.

## Files

- `README.md` — Overview, scope, sources, and offline reproduction instructions.
- `proof.md` — Complete self-contained proofs of Theorems I–IV and Propositions 2.1, 2.2, 3.1, 3.2, and 4.1.
- `verify.py` — Standalone offline exact symbolic and rational verifier (Python 3 stdlib + `sympy`; zero user-level floats, zero `evalf`/`nroots`, zero `assert` statements).
- `check_output.txt` — Captured output of `verify.py` (reproducible identically across isolated environments and hash seeds).
- `log.md` — Timestamped UTC work log recording prior-art checks, exploratory computations, corrections, and final verification replays.
- `issue_draft.md` — Draft Physics Commons solution issue with placeholders for submitter metadata and unchecked consent boxes.

## Reproduction

Requires Python 3 and `sympy` (no network access, no external data files):

```bash
env -i PYTHONHASHSEED=11 python3 -W error -I -B verify.py
```

Running from a clean copy of this directory with `-W error -I -B`, `-W error -I -B -O`, and `-W error -B -s -P -O` (under `PYTHONHASHSEED=11` and `22`) produces output byte-identical to `check_output.txt`.

## Sources

All load-bearing references are refereed journal publications verified directly from their primary PDFs and INSPIRE-HEP metadata:

- K. Becker, M. Becker, M. Haack, and J. Louis, JHEP 06 (2002) 060 — https://doi.org/10.1088/1126-6708/2002/06/060 — https://arxiv.org/abs/hep-th/0204254
- G. Buratti, J. Calderón, and A. M. Uranga, JHEP 05 (2019) 176 — https://doi.org/10.1007/JHEP05(2019)176 — https://arxiv.org/abs/1812.05016
- M. Cicoli, G. Dibitetto, and F. G. Pedro, Phys. Rev. D 101 (2020) 103524 — https://doi.org/10.1103/PhysRevD.101.103524 — https://arxiv.org/abs/2002.02695
- S. Cremonini, E. Gonzalo, M. Rajaguru, Y. Tang, and T. Wrase, JHEP 09 (2023) 075 — https://doi.org/10.1007/JHEP09(2023)075 — https://arxiv.org/abs/2306.15714
- J. Calderón-Infante, I. Ruiz, and I. Valenzuela, JHEP 06 (2023) 129 — https://doi.org/10.1007/JHEP06(2023)129 — https://arxiv.org/abs/2209.11821
- C. Debusschere, F. Tonioni, and T. Van Riet, JHEP 03 (2025) 140 — https://doi.org/10.1007/JHEP03(2025)140 — https://arxiv.org/abs/2407.03715
- M. Etheredge, B. Heidenreich, S. Kaya, Y. Qiu, and T. Rudelius, JHEP 12 (2022) 114 — https://doi.org/10.1007/JHEP12(2022)114 — https://arxiv.org/abs/2206.04063
- M. Etheredge, B. Heidenreich, J. McNamara, T. Rudelius, I. Ruiz, and I. Valenzuela, JHEP 12 (2023) 182 — https://doi.org/10.1007/JHEP12(2023)182 — https://arxiv.org/abs/2306.16440
- T. W. Grimm, D. van de Heisteeg, and F. Revello, JHEP 06 (2026) 184 — https://doi.org/10.1007/JHEP06(2026)184 — https://arxiv.org/abs/2510.12879
- S. B. Giddings, S. Kachru, and J. Polchinski, Phys. Rev. D 66 (2002) 106006 — https://doi.org/10.1103/PhysRevD.66.106006 — https://arxiv.org/abs/hep-th/0105097
- K. Lehnert, Fortsch. Phys. 74 (2026) e70073 — https://doi.org/10.1002/prop.70073 — https://arxiv.org/abs/2509.02632
- S.-J. Lee, W. Lerche, and T. Weigand, JHEP 02 (2022) 190 — https://doi.org/10.1007/JHEP02(2022)190 — https://arxiv.org/abs/1910.01135
- H. Ooguri and C. Vafa, Nucl. Phys. B 766 (2007) 21 — https://doi.org/10.1016/j.nuclphysb.2006.10.033 — https://arxiv.org/abs/hep-th/0605264
- S. Raucci, I. Ruiz, and I. Valenzuela, JHEP 12 (2026) 113 — https://doi.org/10.1007/JHEP12(2026)113 — https://arxiv.org/abs/2603.11163
- T. Rudelius, JHEP 08 (2021) 041 — https://doi.org/10.1007/JHEP08(2021)041 — https://arxiv.org/abs/2101.11617
- T. Rudelius, JHEP 10 (2022) 018 — https://doi.org/10.1007/JHEP10(2022)018 — https://arxiv.org/abs/2208.08989
- G. Shiu, F. Tonioni, and H. V. Tran, JHEP 09 (2024) 158 — https://doi.org/10.1007/JHEP09(2024)158 — https://arxiv.org/abs/2406.17030

Non-load-bearing background and comparison only:
- F. Revello, PoS CORFU2025 (2026) 278 (conference proceedings) — https://doi.org/10.22323/1.509.0278 — https://arxiv.org/abs/2605.10735
- V. Collazuol, A. Grieco, and I. Valenzuela (unrefereed preprint) — https://arxiv.org/abs/2610.24062
