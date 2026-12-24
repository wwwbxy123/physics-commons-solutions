# PC-6432: Does zero Bartnik mass over scalar-flat exteriors force local flatness?

- **Problem:** PC-6432 (`PC-006432`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-6432
- **Claim:** `negative result` (disproof of the conjecture, originating in Anderson 2019, `arXiv:1903.03822v1`, Conjecture 2.2)
- **Official checker:** None (`verification: expert`)

## Result Summary

The answer is **no**. Working with the standard admissible class $\mathcal{C}(\gamma, H)$ of smooth, complete, connected, orientable, single-ended scalar-flat 3-manifolds $(M, g)$ with $\partial M$ isometric to $(\partial\Omega, \gamma)$ (no extra boundary components), exact $H_{\partial M} = H$ (pointing into $M$), compact minimal surfaces permitted, and $W^{2,p}_{-q'}$ decay ($p > 3$, $q' > 1/2$, including all $C^2_{-q}$ with $q > 1/2$)—and equally for any narrower subclass down to $M \cong \mathbb{R}^3 \setminus B_1(0)$ with exact spatial Schwarzschild ends, or enlarged to $H_{\partial M} \le H$ (single-ended) or finitely many $C^2_{-1}$ ends (with $H_{\partial M} = H$)—we prove:

1. **Proposition 2.1 (known):** $m^0_B(\gamma, H) \ge 0$ for every smooth compact connected orientable $(\Omega, g_\Omega)$ with nonempty smooth connected boundary and $R_{g_\Omega} \ge 0$, and if $m^0_B(\gamma, H) = 0$ is *attained*, then $\operatorname{Rm}_{g_\Omega} \equiv 0$.
2. **Theorem 1 (direct counterexamples):** There exist smooth compact 3-balls $\Omega_{\rho_0} \cong \overline{B}_1(0)$ with $A > 0$, $H > 0$, $K_\gamma > 0$ on $\partial\Omega_{\rho_0} \cong S^2$, no closed immersed minimal surfaces in $\Omega_{\rho_0}$, and $m^0_B(\gamma, H) = 0$ (unattained), both with (a) $R_{g_0} \equiv 0$ and $\operatorname{Ric}_{g_0} \neq 0$ everywhere (with exteriors on $\mathbb{R}^3 \setminus B_1(0)$ gluing $C^\infty$-smoothly across $\partial\Omega_{\rho_0}$, $C^m_{-1}$-AF for all $m \ge 0$, of ADM mass $2\varepsilon \to 0$, or exact spatial Schwarzschild of mass in $[\frac{7}{4}\varepsilon, \frac{9}{4}\varepsilon]$, and rescalings $\rho_0^{-2} g_0 \to g_{\mathrm{E}}$ in $C^\infty(\overline{B}_1(0))$), and (b) $R_{g_\Omega^+} \ge 2\tau > 0$ everywhere on $\Omega_{\rho_0}$ (including $\partial\Omega_{\rho_0}$) with the exact same $(\gamma, A, H)$. For sufficiently small $\varepsilon > 0$, $\partial\Omega_{\rho_0}$ is not outer-minimizing and $(S^3 \setminus \{p\}, \hat{g}_\varepsilon)$ contains a closed minimal surface meeting $\operatorname{int}(M_{\rho_0})$.
3. **Theorem 2 (general collapse, conditional on one $C^7_{-\alpha}$ exterior):** Whenever an orientable body $(\Omega, g_\Omega)$ as above admits at least one exterior $(M, g_M) \in \mathcal{C}(\gamma, H)$ that is $C^7_{-\alpha}$-AF for some $\alpha > 1/2$, we have $m^0_B(\gamma, H) = 0$. Whenever $m_{\mathrm{ADM}}(M, g_M) > 0$ (automatic if $\operatorname{Rm}_{g_\Omega} \not\equiv 0$, in which case $0$ is unattained), for every compact $K_0 \subset M$ and $\varepsilon > 0$ there is a smooth complete single-ended scalar-flat metric $g'$ on $M$ itself equal to $g_M$ on an open neighborhood of $K_0 \cup \partial M$, isometric to spatial Schwarzschild outside a compact set, with $0 < m_{\mathrm{ADM}}(M, g') < \varepsilon$.
4. **Corollary 6.3:** $m^0_B(\gamma, H) = 0$ (unattained whenever $\operatorname{Rm}_{g_\Omega} \not\equiv 0$) for every such orientable body with (a) $\partial\Omega \cong S^2$, $K_\gamma > 0$, $H > 0$, or (b) round boundary $(\rho_0^2 g_{S^2}, H_0)$ with $H_0 > -2/\rho_0$ (necessarily $H_0 \le 2/\rho_0$). This includes all closed geodesic balls $\Omega_r \subset (S^3, g_1)$ for $r \in (0, \pi)$ ($R_{g_1} \equiv 6$, $m_H = \frac{1}{2}\sin^3 r > 0$) and all round Schwarzschild sphere data $(\rho_0^2 g_{S^2}, \frac{2}{\rho_0}\sqrt{1 - 2m_{\mathrm{Sch}}/\rho_0})$ for $\rho_0 \ge 2m_{\mathrm{Sch}} > 0$ ($m^0_B = 0 < m_{\mathrm{Sch}}$).
5. **Proposition 6.4 (known, rotational-symmetry contrast):** Smooth warped-product scalar-flat exteriors $dt^2 + f(t)^2 g_{S^2}$ conserve $m_H$ even across $f' = 0$ and force $m_{\mathrm{ADM}} = m_H$ whenever $m_H > 0$ (or $f(t) \to \infty$), so minimizing sequences for round bodies with $m_H > 0$ must break rotational symmetry.

**Scope note:** Theorem 2 does not prove $\mathcal{C}(\gamma, H) \neq \emptyset$ in general, does not treat $H_0 \le -2/\rho_0$ or exteriors with only $C^2_{-q}$ (non-$C^7_{-\alpha}$) decay, and does not apply to Bartnik-mass variants retaining a no-horizon or outer-minimizing condition (such as Dong–Song's $c_B$ or Miao–Xie's $m^0_B$). Non-orientable and multi-ended $q \in (1/2, 1)$ exteriors lie outside Definition 2.1 (see Remark 2.2 in `proof.md`).

## Method

We construct a closed scalar-flat 3-sphere $(S^3, g_0)$ by flattening the triaxial left-invariant family $g_{1,2,c}$ on a small ball in 1-jet-normal coordinates, tuning $c = c_\delta \in (2, 4)$ so the first conformal-Laplacian eigenvalue vanishes, and rescaling by the positive principal eigenfunction. The metric is conformally flat ($\phi^4 g_{\mathrm{E}}$, $\Delta\phi = 0$, $\phi(0) = 1$) on a ball and has no nontrivial static potentials on an enclosing annulus (via the $C^3$-open, scale-invariant matrix $M_{g_{1,2,3}} = \operatorname{diag}(56/3, 20/3, -16/3, 4/3)$, $\det = -71680/81$). Adding a cut-off Green's pole, canceling the compactly supported scalar curvature error via Chruściel–Delay (2003) localized deformation, and applying Kelvin inversion produces complete scalar-flat ends of mass $2\varepsilon \to 0$ without touching $\Omega$. For Theorem 2, we first glue a given $C^7_{-\alpha}$ end to a two-point Brill–Lindquist metric (without Regge–Teitelboim parity, using rescaled center $c = \Lambda\tilde{c}$ and Brouwer's fixed-point theorem), verify non-staticness via three distinct equatorial Ricci eigenvalues, bridge harmonically into a scaled copy $\eta^{-2} g_0$ punctured at a second point $x_2$, invert to mass $2\eta(\phi(x_2) + O(\eta)) \to 0$, and glue the end to spatial Schwarzschild.

## Files

- `proof.md` — Complete proof, prior-art comparison table, and bibliography.
- `verify.py` — Standalone offline exact symbolic/rational verifier (`fractions.Fraction` and `sympy`; 8 suites, 585 exact checks; companion verifier, not an official checker).
- `check_output.txt` — Exact stdout captured from running `verify.py` in a clean isolated directory.
- `log.md` — Timestamped (UTC) work log of literature checks, proof development, and verification runs.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders and unchecked consent boxes).
- `README.md` — This overview.

## Primary Sources

Key directly opened sources (full list of 14 opened sources and 10 bibliography-cited classics in `proof.md` and `issue_draft.md`): Anderson (2019, `arXiv:1903.03822v1`, DOI `10.4310/PAMQ.2019.v15.n3.a4`), Chruściel–Delay (2003, *Mém. Soc. Math. Fr.* 94, DOI `10.24033/msmf.407`, `arXiv:gr-qc/0301073v2`), Corvino (2025, DOI `10.5802/crmeca.275`), Lee–LeFloch (2015, `arXiv:1408.4431v1`, DOI `10.1007/s00220-015-2414-9`), Shi–Tam (2002, `arXiv:math/0301047v1`, DOI `10.4310/jdg/1090425530`), Miao (2002, `arXiv:math-ph/0212025v3`, DOI `10.4310/ATMP.2002.v6.n6.a4`), and Dong–Song (2025, `arXiv:2302.07414v3`, DOI `10.1007/s00222-024-01302-z`). An–Huang (2026, `arXiv:2609.28101v1`) is unrefereed and is cited only for context, never as a premise.

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0, with `mpmath` 1.3.0). No network access or external data files are needed. From a directory containing `verify.py`:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (ending with `ALL CHECKS PASSED (585 exact checks)` and empty stderr; runtime is roughly 30 seconds on one core).
