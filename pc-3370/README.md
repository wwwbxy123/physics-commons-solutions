# PC-3370: Flat-space limit of AdS boundary correlators for spectra with anomalous thresholds

- **Problem:** PC-3370 — https://openrsi.foundation/openrsi-physics/#commons/p/PC-3370
- **Claim:** `partial result`
- **Checker verdict:** no checking program for this problem

## Summary of results

We study the flat-space limit $R \to \infty$ of identical scalar boundary four-point functions $\mathcal{G}_R$ on $\mathrm{AdS}_{d+1}$ ($d \ge 2$, $\Delta_\phi / R \to m > 0$) when the exchanged nonidentity spectrum violates the gap $\Delta' > \sqrt{2}\Delta_\phi$ of van Rees and Zhao (2023), allowing $0 < \Delta_{\mathcal{O}} / \Delta_\phi \le \sqrt{2}$. Working with the pre-amplitude $T_R = (\mathcal{G}_R - \mathcal{G}_{\mathrm{gff}})/\mathcal{G}_c$, we prove five results in `proof.md`:

1. **Exact finite-$R$ Harnack–Montel bounds for the heavy-twist $K_2$ sector (Theorem 1).** For all $d \ge 2$, all $u \in [0, 4m^2)$, and any subset of even-spin primaries with $\tau_{\mathcal{O}} = \Delta_{\mathcal{O}} - \ell_{\mathcal{O}} > 2\Delta_\phi$, the symmetrized spin-2 subtracted dispersion kernel $K_2$ yields explicit single-point and twice-subtracted bounds ($C_1, C_2$) independent of $R$, $\Delta_\phi$, and $d$, with no spectral gap and no large-$\Delta$ saddle-point assumption. This gives holomorphy on $\mathbb{C}\setminus((-\infty,-u]\cup[4m^2,\infty))$, $O(|s|^2)$ growth on closed sectors away from the cuts, and Montel/Vitali compactness.
2. **Normal-scaling extension and dichotomy (Theorem 2, Corollary 2.1).** Under the explicit Polyakov–Regge asymptotic hypothesis (H-PR) (and (H-PW) for $d \notin \{2,4\}$), an $S_3$-symmetric three-channel subtraction $T_R^{\mathrm{sub},3}$ and a two-stage positivity argument extend the construction to all $\mu_0 \in (0, \sqrt{2}]$ for either reflection-separated spectra (no a priori OPE bound, e.g. $\phi^3$ with three test points) or arbitrary spectra with uniformly bounded light-sector density $\rho_\ell^{(R)}$. This yields a fixed-$u$ dispersion relation, Froissart–Martin spin decay, joint holomorphy and $S_3$ crossing on an explicit Bernstein ellipse $\mathcal{U}_0(v, u_*)$, nonlinear partial-wave unitarity, and Cauchy–Schwarz convergence on the Martin–Lehmann ellipse. Conversely, bounded $\rho_\ell^{(R)}$ precludes anomalous thresholds outside $S \cup (4m^2 - u - S)$, complex physical-sheet singularities, and negative discontinuities on disjoint intervals.
3. **Split-spectrum extraction and reflected-correlator suppression (Theorem 3, Lemmas 4.1–4.2).** Splitting at a cutoff $\Lambda \ge 2$ keeps the light sector $\le \Lambda$ resummed at finite $R$ while controlling the heavy-twist sector $> \Lambda$ by Theorem 1, uniquely recovering $T_\infty$ and its anomalous singularities given a resummed light-sector limit and continuation. Independently of any bound on $\rho_{<\Lambda}$, for any gap $\mu_0 > 0$, the reflected connected correlator vanishes exponentially relative to $|\mathcal{G}_c(s,\eta)|$ for all $s > 12m^2$ from the single-point bound $\mathcal{G}_R(2m^2, 2m^2, 0) \le e^{o(\Delta_\phi)}$, and for all $s > 8m^2$ from $\sup_{E'} |\mathcal{G}_R|/\mathcal{G}_{\mathrm{gff}} \le e^{o(\Delta_\phi)}$. A universal all-$d$ diagonal block bound (Lemma 4.1) controls raised-cutoff trimming $\mathcal{G}_R^{\mathrm{trim},\Lambda}$ for $s > \Lambda^2 m^2$, and Lemma 4.2 proves the partial-wave reflection inequality unconditionally in $d = 2$ and $d = 4$ (when $\tau_{\min} \to \infty$) while correcting a factor-of-2 mismatch in the printed partial-wave constant $\mathcal{N}_d$.
4. **Euclidean Witten diagrams, closed-form Landau actions, and the $d = 3$ complex box singularity (Theorem 4).** By Cartan–Hadamard and Fenchel duality, UV-finite Euclidean scalar Witten diagrams converge to $T_G^{\mathrm{flat}}$ strictly inside $\mathcal{R}_G$ and diverge exponentially strictly outside $\overline{\mathcal{R}}_G^{\mathrm{mom}}$. For a light scalar of mass ratio $x = m_\chi / m \in (1/2, 1/\sqrt{2})$, the 3-channel Euclidean region is nonempty iff $x > \sqrt{3/8}$ (triangle) and iff $x > \sqrt{5/12}$ (box; empty everywhere on $E^\circ$ for $x < \sqrt{5/12}$). We solve both the Euclidean 4-point triangle and the $u = 0$ 4-point box AdS Landau actions in closed parametric form, obtaining the exact $\mu = 2$ exponent $a_{\mathrm{box}}(2, x)$, its unique root $m_\chi^* \approx 0.5342601055$, and the unique crossover $\mu_{\mathrm{crit}}(x)$ (with $\mu_{\mathrm{crit}}(2/3)^2 \approx 2.470811$ and $\mu_{\mathrm{crit}}(x) > 2 \iff x < m_\chi^*$). In $d = 3$ ($D = 4$), for every $u \in (u_{\min}, u_{\max})$, we prove the exact complex-conjugate physical-sheet box singularity $I_{\mathrm{box}}^{\mathrm{phys}}(2 - u/2 + iy, 2 - u/2 - iy) = 2\pi^2 / (\sqrt{1 - x^2 u}\sqrt{y^2 - y_0^2}) + O(1)$ as $y \to y_0^+$, with non-cancellation of crossed boxes for $x \in (\sqrt{3/8}, 1/\sqrt{2})$ and $u \in (u_{\min}, \min(u_{\max}, s_a))$.
5. **Rigorous OPE blowup and failure of $\Delta = 2\Delta_\phi$ trimming (Theorem 5).** For $\frac{g}{2}\phi\chi^2$ in all $d \ge 2$, the $O(g^4)$ $[\chi\chi]_{0,0}$ OPE exponent equals $a_{\mathrm{box}}(2x, x) > a_{\mathrm{exch}}(2x)$ for all $x \in (1/2, 1/\sqrt{2})$. In $d = 2$ ($\mathrm{AdS}_3$), for all $x \in (1/2, m_\chi^*)$, super-threshold $[\chi\chi]_{n,\ell}$ states with $\tau = 2\Delta_\phi + 2/3 > 2\Delta_\phi$ have $O(g^4)$ squared OPE coefficients growing at rate at least $a_{\mathrm{box}}(2, x) > 0$, making their contribution to $\tilde c_\ell^{\mathrm{trim}}(s)$ diverge exponentially on $(4m^2, s_{\mathrm{fail}}(x) m^2)$ where $s_{\mathrm{fail}}(x) = 4(2 e^{a_{\mathrm{box}}(2,x)/4} - 1)^2$. At the boundary $x = 1/2$, the exact nonperturbative GFF composite $\frac{1}{\sqrt{2N}}\sum_{i=1}^N :\!\chi_i^2\!:$ exhibits the matching $(27/16)^{\Delta_\phi}$ above-threshold growth in all $d \ge 2$ and breaks $\Delta = 2\Delta_\phi$ trimming on $(4m^2, 4(3^{3/4}-1)^2 m^2)$.

**Why `partial result`:** Unconditional nonperturbative control of the resummed light sector $T_{R,\le\Lambda}^{(u)}$ (especially for $x < \sqrt{5/12}$ where $E_{\mathrm{box}}(x) = \emptyset$), single-correlator unitarity on $(4m^2, \mu_{\mathrm{crit}}(x)^2 m^2)$ for $x \in (1/2, m_\chi^*)$ (and on $(4m^2, 8m^2]$ without the above-$\Lambda$ subdominance hypothesis), (H-PR), and (H-PW) for $d \notin \{2, 4\}$ remain open; see Sections 1.2 and 7 of `proof.md`.

## Files

- `proof.md` — Complete statements, proofs, certified enclosures (Section 5.5), limitations, and references.
- `verify.py` — Standalone offline verification script importing only `__future__` (`annotations`), `fractions`, `sys`, `flint`, and `sympy`: exact SymPy polynomial/rational algebra (no user-level `evalf` or `N` calls; SymPy 1.14.0 may invoke internal `evalf` and non-finite `Float` constructors during symbolic operations) and rigorous `python-flint` (`arb`/`acb`/`fmpq`/`fmpz`) ball arithmetic, with zero user-level floats and `require()` checks (no `assert`).
- `check_output.txt` — Exact output of `verify.py`, verified byte-identical across four clean-directory runs.
- `log.md` — Timestamped (UTC) work log of literature/collision checks, derivations, failed attempts, and verification runs.
- `issue_draft.md` — Draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `python-flint` (tested with 0.9.0), and `sympy` (tested with 1.14.0). Run from this directory (offline, single-threaded):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 python3 -W error -I -B -O verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four commands produce output byte-identical to `check_output.txt`.

## Sources used

- B. C. van Rees and X. Zhao, *Phys. Rev. Lett.* **130**, 191601 (2023), https://doi.org/10.1103/PhysRevLett.130.191601 and https://arxiv.org/abs/2210.15683 (published SCOAP3 OA PDF and arXiv v2 PDF inspected).
- B. C. van Rees and X. Zhao, arXiv:2312.02273v2 (2024), https://arxiv.org/abs/2312.02273 (unrefereed preprint; not used as a proof input; arXiv v2 PDF inspected).
- S. Caron-Huot, D. Mazáč, L. Rastelli, and D. Simmons-Duffin, *J. High Energy Phys.* **05** (2021) 243, https://doi.org/10.1007/JHEP05(2021)243 (published SCOAP3 OA PDF inspected).
- S. Komatsu, M. F. Paulos, B. C. van Rees, and X. Zhao, *J. High Energy Phys.* **11** (2020) 046, https://doi.org/10.1007/JHEP11(2020)046 (published SCOAP3 OA PDF inspected).
- L. Córdova, Y. He, and M. F. Paulos, *J. High Energy Phys.* **08** (2022) 186, https://doi.org/10.1007/JHEP08(2022)186 (published SCOAP3 OA PDF inspected).
- M. Correia, *Phys. Rev. D* **110**, 025012 (2024), https://doi.org/10.1103/PhysRevD.110.025012 (published SCOAP3 OA PDF inspected).
- M. Hogervorst and S. Rychkov, *Phys. Rev. D* **87**, 106004 (2013), https://doi.org/10.1103/PhysRevD.87.106004 and https://arxiv.org/abs/1303.1111 (arXiv v2 PDF inspected; publisher PDF not opened).
- S. Caron-Huot, *J. High Energy Phys.* **09** (2017) 078, https://doi.org/10.1007/JHEP09(2017)078 and https://arxiv.org/abs/1703.00278 (arXiv v2 PDF inspected; publisher PDF not opened).
- S. Pal and G. Rogelberg, arXiv:2611.11594v1 (2026), https://arxiv.org/abs/2611.11594 (unrefereed preprint; not used as a proof input; arXiv v1 PDF inspected).
