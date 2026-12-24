# PC-3014: One-Loop Charged-Scalar Stability of the 4D Quasicrystalline Heterotic Orbifold

- **Problem:** PC-3014 (PC-003014) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-3014
- **Claim:** `partial result`
- **Checker verdict:** `no checking program for this problem` (expert verification)

## Overview

This package analyzes the one-loop effective potential, charged-scalar masses, and weakly coupled background stability of the four-dimensional, tachyon-free, nonsupersymmetric $\mathbb{Z}_5$ quasicrystalline heterotic orbifold of Baykara, Tarazi, and Vafa (`arXiv:2406.00185v1`, *Phys. Rev. Lett.* 136, 061602 (2026), DOI `10.1103/3c5v-yv16`).

Main established results (full proofs and exact enclosures in `proof.md`):

- **Certified one-loop vacuum energy:** $I_Z = -111.009578235678033 \pm 2.23\times 10^{-16}$ and $\Lambda_1 / M_s^4 = 0.0356131987583582212 \pm 3.27\times 10^{-20}$ (the $q^{\le 1}\bar q^{\le 1}$ truncation printed in `arXiv:2406.00185v1` Appendix B gives $0.03135457996362604 \pm 3.70\times 10^{-18}$, accounting for their $3.13\times 10^{-2}\,\alpha'^{-2}$; the converged value is $13.58\%$ larger).
- **Exact one-loop masses of all 219 untwisted charged scalars** (full genus-1 torus two-point amplitude, FI included without double counting, 1PR graviton tadpole $-\Lambda_1/M_P^2$ subtracted): $111$ complex ($222$ real) scalars are tachyonic and $108$ complex ($216$ real) have $m^2 > 0$. Two orthogonal $U(1)$ insertions ($Q_\perp$ and $Q_0 = 2 Q_a + Q_2$) vanish identically on $\mathbb{H}$, and a 5-torsion identity yields $2 M_b(\tau) + 3 M_f(\tau) \equiv \mathrm{Tr}_{\mathrm{LH}}(Q)$. In $E_8$, the one-loop mass has the opposite sign to the naive $\mathcal{N}=1$ FI term; in $E_7$, the non-anomalous $U(1)_v$ receives a large effective FI term.
- **Tree-level potential, flat space, and shifted untwisted minima:** no cubic charged-scalar couplings; $\Delta V = O(g^2 M_s^4)$ (two-loop, cannot cancel $\Lambda_1$); every untwisted flat direction spans at most one complex direction in each of $E_8$ and $E_7$ and preserves $Z(\tau; t) \equiv Z(\tau; 0)$, with an explicit 6-complex-dimensional $U(2,3)/(U(2)\times U(3))$ Coxeter-frame branch retaining a tachyonic $3(\mathbf{1})$ ($m^2 = m_{10}^2 < 0$); exact $E_8$ global minima $P_a$ ($30$ eaten, $106$ massive, $140$ massless real modes) and $P_b$ ($33/147/96$); $E_7$ $T=0$ minimum at $1/108$ (global on $T=0$, Morse–Bott strict local minimum on $\mathbb{C}^{3\times 27}$ modulo $G_0 \times U(3)$: $133$ positive, $25$ eaten, $4$ $\mathbb{CP}^2$ flat); exact mixed quartic $V_{0,\Phi\chi}$ giving strictly negative $\Delta m_{\chi_j}^2 < 0$ for all $135$ twisted scalars at $P_a + P_{E_7}$.
- **4D backgrounds:** strict no-go for maximally symmetric $\mathrm{AdS}_4$, $\mathrm{Mink}_4$, $\mathrm{dS}_4$, and for $\mathrm{AdS}_3 \times S^1$ (with string-frame radius $L_{S^1} M_s \gg 1$) in the weakly coupled 4D EFT, at the origin, along all untwisted flat directions, and at $O(g M_P)$ shifts (unconditional for $\chi = 0$; assuming finite $m_\chi^2(0) = O(g^2 M_s^2)$ and finite $V_{0,\chi\chi}$ when $\chi \neq 0$). On both exact static 4D Dudas–Mourad branches, all three tachyonic untwisted multiplets admit compactly supported smooth trial functions with $M_3^2[f] < 0$ (Rayleigh quotient $\frac12 + \frac{\pi^2}{4} < 4.381$, hence $\inf\sigma < 0$ for every self-adjoint extension) in the weakly coupled, low-curvature interior. On the exact cosmological climbing-scalar branch, $m_E^2(t) < 0$ at all times with conical Legendre growth ($c < -1/4$).
- **2D flux compactification $\mathrm{AdS}_2 \times S^2$** (distinct from $\mathrm{AdS}_4$): strict no-go at the origin for all pure-magnetic and dyonic Freund–Rubin fluxes at $g \ll 1$, $L_2 M_s \gg 1$ (using only finiteness of $m_\chi^2(0) = O(g^2 M_s^2)$ when $E_\perp \neq 0$). At $P_a$ with pure magnetic $U(1)_0$ flux of large integer quantum $P$ ($g P \approx 1.4895$, $L_1 M_s = \frac94\sqrt{10}\,P$), all $216$ $E_7$ and twisted scalars are Landau-lifted to $O(g M_s^2)$, all $140$ massless $E_8$ modes are protected against perturbative tadpoles under $\mathrm{Spin}(7)\times SO(3)_{\mathrm{diag}} \times \langle (-1)_{23}\rangle$ (locally; $(\mathrm{Spin}(7)\times \mathrm{Spin}(3)_{\mathrm{diag}})/\mathbb{Z}_2$ on spinors, with level-matched dressed representative $\tilde\iota$) and remain above $m_{\mathrm{BF}}^2 = -1/(4 L_1^2)$, and all propagating 4D Einstein–Maxwell–dilaton–axion KK modes ($\ell \ge 0$) satisfy $m^2 > 4 L_1^{-2}$ (at the heterotic axion–photon coupling $\kappa_a = \sqrt{2}$), yielding a perturbatively BF-safe 2D vacuum within the 4D EFT assuming finite $m_\chi^2(0) = O(g^2 M_s^2)$ and standard perturbative scaling of subleading corrections.

**Open remainder:** the $135$ twisted-sector ($\hat g^2 + \hat g^3$) one-loop squared masses $m_\chi^2(0)$ at the origin, the four-twisted tree-level quartic $V_{0,\chi\chi}$, string-scale ($g|\chi| = O(M_s)$) twisted blow-ups, two-loop lifting of remaining flat modes, global optimality of $1/108$ for $T \neq 0$, non-geometric internal fluxes outside the 4D EFT, and non-perturbative stability of $\mathrm{AdS}_2 \times S^2$. In particular, whether a shifted charged-scalar configuration on the 4D Dudas–Mourad runaway is tachyon-free remains open.

## Files

- `proof.md` — Complete, self-contained mathematical and physical derivation, certified tables, caveats, and references.
- `verify.py` — Standalone offline verification script (Python 3 stdlib, `sympy`, `python-flint`; zero floating-point literals, zero `assert` statements, strict `require()` checks, `arb`/`acb` ball arithmetic at 60 decimal digits).
- `check_output.txt` — Exact stdout of `verify.py`, verified byte-identical across four clean-directory invocations.
- `log.md` — Timestamped (UTC) research, prior-art search, and verification log.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders left for submission metadata and unchecked consent boxes).

## Reproduction

Tested with Python 3.13.18, `sympy` 1.14.0, and `python-flint` 0.9.0 (single thread, ~16–20 s, ~100 MB peak RSS). From an empty working directory, run:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B /path/to/verify.py
```

The same output is reproduced byte-identically under `-W error -I -B -O`, and under `-W error -B -s -P -O` (note `-P` requires Python 3.11+) with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`.

## Primary Sources

1. Z. K. Baykara, H.-C. Tarazi, and C. Vafa, *Phys. Rev. Lett.* 136, 061602 (2026), https://arxiv.org/abs/2406.00185v1 — SCOAP3: https://repo.scoap3.org/records/104744 — DOI: https://doi.org/10.1103/3c5v-yv16
2. Z. K. Baykara, D. Robbins, and S. Sethi, *SciPost Phys.* 15, 224 (2023), https://arxiv.org/abs/2212.02557v2 — DOI: https://doi.org/10.21468/SciPostPhys.15.6.224
3. J. J. Atick, L. J. Dixon, and A. Sen, *Nucl. Phys. B* 292, 109–149 (1987), SLAC-PUB-4235 — DOI: https://doi.org/10.1016/0550-3213(87)90639-0
4. S. Abel and K. R. Dienes, *Phys. Rev. D* 104, 126032 (2021), https://arxiv.org/abs/2106.04622v2 — DOI: https://doi.org/10.1103/PhysRevD.104.126032
5. A. R. Diaz Avalos, A. E. Faraggi, V. G. Matyas, and B. Percival, *Eur. Phys. J. C* 83, 926 (2023), https://arxiv.org/abs/2302.10075v2 — DOI: https://doi.org/10.1140/epjc/s10052-023-12059-9
6. E. Dudas and J. Mourad, *Phys. Lett. B* 486, 172–178 (2000), https://arxiv.org/abs/hep-th/0004165v1 — DOI: https://doi.org/10.1016/S0370-2693(00)00734-6
7. E. Dudas, N. Kitazawa, and A. Sagnotti, *Phys. Lett. B* 694, 80–88 (2010), https://arxiv.org/abs/1009.0874v1 — DOI: https://doi.org/10.1016/j.physletb.2010.09.040
8. I. Basile, J. Mourad, and A. Sagnotti, *JHEP* 01 (2019) 174, https://arxiv.org/abs/1811.11448v2 — DOI: https://doi.org/10.1007/JHEP01(2019)174

See Section 8 of `proof.md` for full access disclosures (arXiv/preprint versions inspected and Crossref update checks).
