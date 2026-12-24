# PC-12770: Perturbative control, one-loop spectra, and non-Gaussian tail bounds for strong-turn inflationary PBHs

- **Problem:** PC-12770 (`PC-012770`), *Primordial black holes from perturbatively controlled strong turns during inflation* — https://openrsi.foundation/openrsi-physics/#commons/p/PC-12770
- **Claim:** `partial result`
- **Official checker:** none (`verification: expert`; no checking program for this problem)

## Summary of results

This package neither constructs a complete model meeting all three criteria (i)–(iii) of PC-12770 nor proves an unconditional no-go. It proves six results (Proposition 1 and Theorems 1–5, plus Corollary 3.1) in `proof.md`, backed by exact symbolic algebra and rigorous ball arithmetic in `verify.py`:

1. **Proposition 1 (Fermi Hamiltonian and $P(X)$ matching):** Exact decoupling-limit Hamiltonian for a constant-speed turning two-field nonlinear sigma model and exact matching of the imaginary-sound-speed EFT parameter $\mathcal{A}$, identifying the locus $\mathcal{A} = -1$ ($g_3 = 3m(c_2 - 2)$) and noting a factor-of-2 discrepancy in Eq. (4.35) of arXiv:1907.10403v2 (its right-hand side equals $\lambda/\Sigma$ rather than $2\lambda/\Sigma$).
2. **Theorem 1 (Universal one-loop-to-tail bounds):** Exact Chernoff upper bound on any quadratic Gaussian chaos $\mathcal{C}_1^{(1)} + \mathcal{C}_1^{(2)}$ in terms of $\varepsilon_{22}$ and $q_{\mathrm{op}}$; a window-independent partial-wave Minkowski bound on $q_{\mathrm{op}}$ for all $M \in L^2(\mathbb{R}_+, \mathrm{d}\ln k)$; and an all-orders weighted Cameron–Martin inequality with Banach fixed-point and Volterra (Bihari–LaSalle) lower bounds on the classical large-deviation rate function.
3. **Theorem 2 (Sharp-turn two-field model; catalog entry point):** In the top-hat decoupling limit for all $m = 3 + \xi \in [0, 4)$, exact two-oscillator diagonalization, backreaction bounds including both adiabatic and entropic quanta (distinguishing fixed-time exit from autonomous $\sigma$-exit), certified uniform bounds $\mathcal{P}_{\mathrm{cap}} \le [2.44829 \times 10^{-5} \pm 1.79 \times 10^{-11}]$ ($\varepsilon_\rho = 0.1$) and $[4.14780 \times 10^{-5} \pm 3.57 \times 10^{-11}]$ ($\varepsilon_\rho = 0.2$) for $\delta \le 0.5$ at $\mathcal{P}_0 = 2.1 \times 10^{-9}$ (excluding $\beta \ge 10^{-16}$ at the quadratic-chaos level for $\varepsilon_{22} \le 0.1$), exact second- and third-order $\sigma$-exit matching, coupling-independent lower bounds on peak $\mathcal{P}_{22}$ ($\pi/(20\Theta)$ fixed-time and $5\pi/(4\Theta)$ $\sigma$-exit at $m = 0$), and the exact $\mathcal{O}(\Theta^{-1/2}\eta_\perp^4 \mathcal{P}_{\max}^2)$ asymptotic of $\mathcal{P}_{13} + \mathcal{P}_4$ at $m = 0$, $\kappa = 1$. Both Fig. 5 benchmarks of arXiv:2307.08358v1 violate $\rho_{\mathrm{pert}}/\dot{\sigma}_0^2 < 1$ and growing-mode $D_{\mathrm{core}}$ $\mathcal{P}_{22,\mathrm{avg}}(1) < \mathcal{P}_{\mathrm{avg}}(1)$ for all $(c_2, g_3) \in \mathbb{R}^2$ under both exit prescriptions (at $m_{\mathrm{out}} = 0$).
4. **Theorem 3 and Corollary 3.1 (Complete EFT one-loop spectrum):** Complete late-time ($\eta \to 0^-$) in-in one-loop scalar power spectrum of the imaginary-sound-speed EFT through $\mathcal{O}(x^2 \ln x)$, including the mixed cubic diagram, all four momentum regions, $\mathcal{P}_{13}$, all three quartic operators (including $H_4^{\mathrm{LT}}$), and all $\rho e^{-2x}$ decaying-mode/quantum terms (proved $\mathcal{O}(x)$). Corrects the $\mathcal{A}^2 x^3$ coefficient in Eq. (3.4) of arXiv:2503.18516v2 from $(8\ln 2 - 5)/96$ to $(8\ln 2 - 5)/32$, finds $\mathcal{P}_{13}/(\mathcal{P}_\zeta^2 \gamma^2) = \frac{9}{32}(\mathcal{A}^2 - 1) x^2 \ln x + \mathcal{O}(x^2)$, proves $x^5$ and $x^4$ cancel in $\mathcal{P}_{22}$ (and $x^2 \ln x$ and $x^2$ cancel in $\mathcal{P}_{13}$) at $\mathcal{A} = -1$, and gives $q_{\mathrm{op}}/\sqrt{\varepsilon_{22}} \le \frac{5}{4\sqrt{2\ln 2 - 1}} x^{-1/2}(1 + \mathcal{O}(x^{-1}\sqrt{\ln x}))$ for $\mathcal{A} \ne -1$.
5. **Theorem 4 (WKB dispersion concavity):** Strict concavity and global cubic deficit of the two-field WKB phase $\Phi(\kappa)$ on $(0, \sqrt{4 - m})$, reproducing the empirical folded-bispectrum factor $\frac{1}{2\lambda}(k_1/k_2 + k_1/k_3)$ of arXiv:2604.01035v2 (Eqs. (23)–(24)) at $m = 2$, and reducing the WKB-phase-regulated $\mathcal{P}_{22}/\mathcal{P}_\zeta^2$ scaling to $\eta_\perp^{10/3}$ ($\mathcal{A} \ne -1$) and $\eta_\perp^2 \ln \eta_\perp$ ($\mathcal{A} = -1$).
6. **Theorem 5 (Hamiltonian-canceled broad-turn family, $m_{s,\mathrm{eff}}^2 = 2 H^2$):** Explicit two-field constant-turn family with $m_s^2 = (2 - 4\eta_\perp^2) H^2 < 0$ and $\mathcal{P}_\zeta/\mathcal{P}_0 = \sinh(2\pi\eta_\perp)/(2\pi\eta_\perp)$ (giving $\mathcal{P}_\zeta = [0.008553548 \pm 4.32 \times 10^{-11}] < 10^{-2}$ at $\eta_\perp = 3$, $\mathcal{P}_0 = 2.1 \times 10^{-9}$), canceling all $\eta_\perp^2$-enhanced Hamiltonian nonlinearities, with exact rational Bessel-limit variances and $\mathcal{O}(\eta_\perp^0 \mathcal{P}_\zeta)$ backreaction (paired with certified Coulomb-wave integrals on $z \in (0, 2\eta_\perp]$ at $\eta_\perp \in \{5/2, 3, 5\}$), and $\mathcal{P}_{22}^{\mathrm{Bessel}}/\mathcal{P}_\zeta^2 = \frac{2}{3}\ln w_{\mathrm{cap}} + \mathcal{O}(1)$ at $c_2 = 3$.

What remains open for a full solution is itemized in Section 7.2 of `proof.md`: smooth finite-duration turn-on/turn-off, full finite-$\eta_\perp$ UV-renormalized $\mathcal{P}_{22} + \mathcal{P}_{13} + \mathcal{P}_4$ in the Coulomb family (and full two-field WKB amplitude/vertex error bounds), the full $(3+1)$-dimensional non-Gaussian tail PDF at $\beta \sim 10^{-16}$, and the profile-dependent numerical-relativity collapse threshold $\mathcal{C}_{\mathrm{th}}$.

## Contents

- `proof.md` — full statements, proofs, certified numerical tables (Tables 1–5 and the Section 4 EFT table), scope/open items, and references.
- `verify.py` — standalone offline verification script using only Python standard library (`sys`), SymPy (1.14.0), and python-flint (0.9.0, `arb`/`acb`/`arb_mat`/`fmpq`). Uses no user-level IEEE-754 floats, no uncertified quadrature, and no `assert` statements (all checks pass through `require()`, checking `type(cond) is bool` and raising `RuntimeError`). Note that SymPy may execute internal heuristic steps inside `simplify`/`series`, so we do not claim zero internal floats inside SymPy; identities are checked by exact canonical cancellation and paired with rigorous `arb` ball arithmetic where applicable.
- `check_output.txt` — exact stdout of `verify.py` (80 lines, 3,829 checks passed, exit code 0, empty stderr).
- `log.md` — plain-text work log covering prior-art/collision searches, exploratory attempts, errors corrected, and verification runs.
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders left for the human submitter; not posted).

## Reproduction

Copy `verify.py` into an empty directory and run with Python 3.13.18 having `sympy==1.14.0` and `python-flint==0.9.0` installed (single-threaded, offline; roughly 1 minute and ~100 MiB peak RSS):

```bash
env -i PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

Compare stdout against `check_output.txt`. Determinism was also checked with `-W error -I -B -O` and with `-W error -B -s -P -O` under `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22` (all four runs produced byte-identical output; note `-I` ignores `PYTHONHASHSEED`, which is why the hash-seed runs use `-B -s -P -O`).

## Sources used

All 12 cited sources were inspected via their arXiv PDFs (not the publisher PDFs); Crossref `filter=updates:` returned zero updates/errata for all 11 journal DOIs on 2026-12-24. Full bibliographic details appear in `proof.md`:

- arXiv:1805.12563v2 (JCAP 11 (2018) 005, DOI `10.1088/1475-7516/2018/11/005`) — https://arxiv.org/abs/1805.12563
- arXiv:1902.03221v2 (Phys. Rev. Lett. 123 (2019) 201302, DOI `10.1103/PhysRevLett.123.201302`) — https://arxiv.org/abs/1902.03221
- arXiv:1907.10403v2 (JHEP 01 (2020) 073, DOI `10.1007/JHEP01(2020)073`) — https://arxiv.org/abs/1907.10403
- arXiv:2004.06106v3 (Phys. Rev. Lett. 125 (2020) 121301, DOI `10.1103/PhysRevLett.125.121301`) — https://arxiv.org/abs/2004.06106
- arXiv:2004.08369v3 (Phys. Lett. B 841 (2023) 137921, DOI `10.1016/j.physletb.2023.137921`) — https://arxiv.org/abs/2004.08369
- arXiv:2012.02761v3 (JCAP 08 (2021) 030, DOI `10.1088/1475-7516/2021/08/030`) — https://arxiv.org/abs/2012.02761
- arXiv:2307.08358v1 (JCAP 04 (2024) 029, DOI `10.1088/1475-7516/2024/04/029`) — https://arxiv.org/abs/2307.08358
- arXiv:2310.19857v1 (Living Rev. Relativ. 28 (2025) 1, DOI `10.1007/s41114-024-00053-w`) — https://arxiv.org/abs/2310.19857
- arXiv:2503.18516v2 (JCAP 11 (2025) 039, DOI `10.1088/1475-7516/2025/11/039`) — https://arxiv.org/abs/2503.18516
- arXiv:2604.01035v2 (JCAP 09 (2026) 083, DOI `10.1088/1475-7516/2026/09/083`) — https://arxiv.org/abs/2604.01035
- arXiv:2606.18095v2 (JCAP 10 (2026) 066, DOI `10.1088/1475-7516/2026/10/066`) — https://arxiv.org/abs/2606.18095
- arXiv:2606.18248v3 (unrefereed preprint, no journal DOI) — https://arxiv.org/abs/2606.18248
