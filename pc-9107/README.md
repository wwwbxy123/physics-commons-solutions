# PC-9107: Effective-Potential Coefficient for the Chiral Condensate on the Veneziano QCD Fixed-Point Branch

- **Problem:** PC-9107 (`PC-009107`) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-9107
- **Claim:** `partial result` (no official milestones; expert verification, no official checking program)

## Summary of Results

We study the intensive 1PI effective-potential density $v(\hat\sigma) = C(\varepsilon)|\hat\sigma|^{4/\Delta(\varepsilon)}$ for the quark bilinear $O = \sum_{f=1}^{N_f} \bar q_f q_f$ on the Veneziano Caswell–Banks–Zaks (CBZ) fixed-point branch ($\varepsilon = 11/2 - N_f/N_c > 0$, $\Delta(\varepsilon) = 3 - \gamma_m^*(\varepsilon)$) in the standard 1PI convention ($V^{1\mathrm{PI}} = -\Gamma/\mathcal{V}_4 = +\Gamma_E/\mathcal{V}_4$, $J = \partial V^{1\mathrm{PI}}/\partial\sigma$):

1. **Exact perturbative expansions (formal, convergence-unchecked; conditional on published multi-loop $\overline{\mathrm{MS}}$ QCD inputs):** In both the $\overline{\mathrm{MS}}$-matched RG-invariant scheme and the strictly scheme-independent intensive unit-normalized CFT convention ($\langle O_{\mathrm{CFT}}(x) O_{\mathrm{CFT}}(0)\rangle_0 = N_c N_f / |x|^{2\Delta}$), we compute the reduced amplitudes $\widetilde{\mathcal{G}}, \mathcal{G}_{\overline{\mathrm{MS}}}, \widetilde{\Phi}, \Phi_{\overline{\mathrm{MS}}}$ (plus the partial-mass $\widetilde{\mathcal{G}}(\nu; \varepsilon)$ and probe-flavour spectral coefficient $4\pi^2 \tilde r_0$) analytically through full $\mathrm{N}^4\mathrm{LO}$ ($O(\varepsilon^4)$, independent of the unknown six-loop $b_{5,0}$), and $A_{\overline{\mathrm{MS}}}, \widetilde{A}, \widetilde{\Psi}, \Psi_{\overline{\mathrm{MS}}}$ analytically through $\mathrm{N}^3\mathrm{LO}$ plus their exact $\mathrm{N}^4\mathrm{LO}$ coefficients in terms of $\hat\kappa_5$ (equivalently $b_{5,0}$), as well as all $\varepsilon^4 \tilde L_\varepsilon^k$ ($k = 1, 2, 3, 4$) terms of $C_{\mathrm{CFT}}(\varepsilon)$.
2. **Small-$\varepsilon$ sign (conditional on LO asymptotic validity of the CBZ expansion):** As $\varepsilon \to 0^+$, $A_{\overline{\mathrm{MS}}}(\varepsilon) = \frac{25}{128\pi^2\varepsilon}(1 + O(\varepsilon)) > 0$, so $C(\varepsilon) < 0$ already near Banks–Zaks in every positive multiplicative normalization: $C_{\mathrm{CFT}}(\varepsilon) = -\frac{3}{2\pi^2}(4\varepsilon/25)^{1/3}[1 + O(\varepsilon|\ln\varepsilon|)]$ and $C_{\overline{\mathrm{MS}}}(\varepsilon) = -\frac{3}{4}(32\pi^2\varepsilon/25)^{1/3}[1 + O(\varepsilon|\ln\varepsilon|)]$ (with $O(\varepsilon)$ relative remainders for the $O(\varepsilon|\ln\varepsilon|)$ error; $o(1)$ suffices for the sign). Thus $C(\varepsilon)$ cannot undergo a first sign reversal from positive to negative starting from $\varepsilon = 0^+$. Because $\Delta \in (2, 3) > d/2 = 2$, $C < 0$ arises from subtracting the UV-divergent $-\frac{1}{2}\chi_0 J^2$ contact term and does not indicate vacuum instability (both the contact-term-retained potential $v_{\mathrm{reg}}$ and the Hubbard–Stratonovich dual $v_{\mathrm{HS}}$ are positive/bounded below for $A > 0$).
3. **Pure-YM IR decoupling and truncated-model certifications:** We compute the NLO Veneziano expansion of $\Lambda_{\overline{\mathrm{MS}}}^{\mathrm{YM}}/\bar m \propto \varepsilon^{-51/121}\exp(-225/(88\varepsilon) + 137/550 + O(\varepsilon))$ (giving an $O(N_c^0)$ shift $\Delta A_{\overline{\mathrm{MS}}}^{\mathrm{YM}} \propto \varepsilon^{-204/121}\exp(-225/(22\varepsilon))$), and certify in 120-digit ball arithmetic the signs, roots, and Padé tables of the truncated series plus strict positivity $\mathcal{G}_{\overline{\mathrm{MS}}}^{(5\mathrm{L})} > 1$ across the entire five-loop fixed-order $\overline{\mathrm{MS}}$ IR branch up to $\varepsilon_{\mathrm{mer}} = 1.1773673406$ ($x_{\mathrm{mer}} = 4.3226326594$). These bounds apply strictly to the truncated models.
4. **Structural and conditional nonperturbative constraints:** Under explicit reflection-positivity and uniform-scaling hypotheses, $A_{\mathrm{CFT}} < 0$ ($C_{\mathrm{CFT}} > 0$) for $1 < \Delta < 2$, while near $\Delta = 2$, $A_{\mathrm{CFT}} = \frac{\pi^2}{2(\Delta - 2)} + O(1)$ and $C_{\mathrm{CFT}} = -\frac{\Delta - 2}{2\pi^2}[1 - (\Delta - 2)\ln|\Delta - 2| + O(|\Delta - 2|)]$. For finite-volume Ginsparg–Wilson or anti-Hermitian chiral Dirac operators with positive gauge measure, we prove exact $s = m^2$ factorization, $4 m^2 N_c F''(m^2) = (\chi_\pi - \chi_\delta) - \chi_{\mathrm{disc}}$, and Hölder concavity in $\nu = n_h/N_f$; under explicit scaling-limit hypotheses (H1)–(H3) for $2 < \Delta < 3$, $A < 0$ holds iff $\hat\chi_{\mathrm{disc}} > \hat\chi_{\pi-\delta}$, and $A(1; \varepsilon) \le A(\nu; \varepsilon) \le A(0^+; \varepsilon)$ with $A(0^+; \varepsilon) > 0$.
5. **Open remainder:** Nonperturbative finite-$\varepsilon$ sign reversal of $A(\varepsilon)$ (or $C(\varepsilon)$) in the strongly coupled interior of the conformal window, whether the branch reaches $\Delta \le 2$, the sign/value of $c_{\mathrm{YM}}$, the unknown six-loop $b_{5,0}$, and rigorous asymptotic/convergence proofs remain open.

## Method

We combine exact fixed-point RG integration of the $\overline{\mathrm{MS}}$ vacuum-energy anomaly (and its $d = 4 - 2\eta$ characteristic-integral resummation), the 4D spectral-to-position-space Fourier transform of the non-singlet scalar correlator, the stationary Legendre transform, exact rational/symbolic series algebra (`fractions.Fraction`, SymPy), and certified 120-digit ball arithmetic (`python-flint` `arb`/`acb`/`fmpq`) for root isolation, Padé approximants, and fixed-order branch subdivision.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete, self-contained proof, prior-art comparison table, exact formulas, certified tables, and full bibliography.
- `verify.py` — standalone offline verifier (no float literals, no `float()`, no `assert` statements; strict `require()` checks).
- `check_output.txt` — exact stdout captured from `verify.py` (`14061` verified `require()` calls).
- `log.md` — timestamped UTC work log (searches, checks, errors, and verification runs).
- `issue_draft.md` — draft Physics Commons solution issue (with explicit placeholders for identity, materials, AI tool/trajectory, and unchecked consent boxes).

## Reproduction

Requires Python 3.13 (tested with 3.13.18), SymPy 1.14.0 (with mpmath 1.3.0), and python-flint 0.9.0. No network access or external data files are needed. From a directory containing `verify.py` and `check_output.txt`:

```bash
env -i PATH=/usr/bin:/bin \
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > out.txt
cmp out.txt check_output.txt
```

(If `python3` lives in a virtual environment, invoke that interpreter's path directly while keeping `-W error -I -B`.) Expected runtime is about 50–85 seconds on one CPU core, with 0 bytes on stderr and output ending in `ALL CHECKS PASSED (14061 verified require() calls)`.

## Primary Sources

See `proof.md` (References, Section A) for the full list of 19 directly opened primary PDFs (18 published, all verified with zero Crossref `filter=updates:` entries, plus the unrefereed posing preprint arXiv:2611.18828v1, never used as a premise) and Section B for 8 classic background works cited via bibliography only. The core multi-loop $\overline{\mathrm{MS}}$ inputs are Herzog et al. (JHEP 02 (2017) 090, arXiv:1701.01404v2; JHEP 08 (2017) 113, arXiv:1707.01044v2), Luthe et al. (JHEP 01 (2017) 081, arXiv:1612.05512v2), Baikov and Chetyrkin (PoS RADCOR2017 (2018) 025), Maier, Marquard, and Schröder (JHEP 08 (2026) 018, arXiv:2605.10635v1), and Chetyrkin, Kniehl, and Steinhauser (Nucl. Phys. B 510 (1998) 61–87, arXiv:hep-ph/9708255v2).
