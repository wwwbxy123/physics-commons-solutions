# PC-9558: Large-Sphere Limit of the Spacetime Bartnik Mass

- **Problem:** PC-9558 (PC-009558) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-9558
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`; no checking program for this problem)

## Result

Let $(M, g, K)$ be a smooth, connected, complete, boundaryless, one-ended three-dimensional asymptotically flat initial data set of decay order $q > 1/2$ with $\mu, J \in L^1(M)$, dominant energy condition $\mu \ge |J|_g$, and ADM mass $m = \sqrt{E^2 - |P|^2}$, and let $\Sigma_r = \{|x| = r\}$ be large coordinate spheres with prescribed spacetime Bartnik data $(\gamma, H, p, \omega^\perp)$.

- **Theorem 1.1 (enclosing-area dichotomy, unconditional):** For $m > 0$ and every $\delta \in (0, m/2)$, there exist $r_*$ and an explicit constant $A_*(\delta)$ depending only on $(E, |P|, \delta)$ (independent of $r$ and of the exterior) such that for all $r \ge r_*$, every admissible DEC exterior $(M_{\mathrm{ext}}, g_{\mathrm{ext}}, K_{\mathrm{ext}})$ of $\Sigma_r$ (any decay order $q_{\mathrm{ext}} > 1/2$, arbitrary topology, not assumed orientable) satisfies $E_{\mathrm{ext}} \ge |P_{\mathrm{ext}}|$ and either $m_{\mathrm{ADM}}(M_{\mathrm{ext}}) \ge m - \delta$ or $A_{\min, g_{\mathrm{ext}}}(\Sigma_r) \le A_*(\delta)$ (witnessed by a smooth, closed, connected, embedded surface in $\operatorname{int}(M_{\mathrm{ext}})$ bounding a compact connected region with $\Sigma_r$).
- **Corollary 1.2 (definition (a), settled unconditionally):** Under the area outer-minimizing condition (a), $\lim_{r \to \infty} m_B^{(a)}(\Sigma_r) = \sqrt{E^2 - |P|^2}$ holds in full generality (including $K \not\equiv 0$, $P \ne 0$, arbitrary $q > 1/2$ without Regge–Teitelboim parity or extra $\operatorname{tr}_g K$ decay, and $m = 0$). The proof does not assume the spacetime Penrose inequality and invokes only published, peer-reviewed theorems.
- **Corollary 1.3 (definition (b) and variants):**
  - If $m = 0$, then $m_B^{(b)}(\Sigma_r) = 0$ for all sufficiently large $r$.
  - If $m > 0$, under the standard $C^2$ (possibly disconnected) generalized apparent horizon (GAH) convention of Eichmair (2010), any orientable (b)-admissible exterior with $m_{\mathrm{ADM}} < m - \delta$ ($r \ge r_*$) satisfies $A_{\min, g_{\mathrm{ext}}}(\Sigma_r) \le A_*(\delta)$ and every perimeter-minimizing hull of $\Sigma_r$ in $M_{\mathrm{ext}}$ has boundary support intersecting $\Sigma_r$.
  - The sharp limit $\sqrt{E^2 - |P|^2}$ holds unconditionally for any admissible subclass with $A_{\min}(\Sigma_r) \to \infty$ uniformly (including spherically symmetric (b)-admissible exteriors), for smooth orientable isometric extensions of $(\Omega_r, g, K)$ with no closed embedded $C^2$ GAH enclosing $\Sigma_{r - L(r)}$ ($0 < L(r) \le r/2$, $L(r) \to \infty$), and for the $\mathbf{b}$-admissible spacetime Bartnik mass of Andersson–Khuri–Mars–Simon (2026) (every closed minimal surface lies in $\Omega_r$).
- **Still open:** Pure boundary-only definition (b) for $m > 0$ (where GAHs are excluded only inside $M_{\mathrm{ext}}$, so a perimeter-minimizing hull of area $\le A_*(\delta)$ may touch $\Sigma_r$) remains open.

## Method

Rather than filling $\Sigma_r$ with a black-hole horizon (where the suboptimal spacetime Penrose inequality loses a large constant factor), we fill $\Sigma_r$ with a dilute, rest-frame, time-symmetric conformally flat dust ball of radius $\rho_0 = a_1 r$ and mass $m_1 = m - \delta/8$, joined to $\Sigma_r$ via a logarithmic bend of a boosted isotropic Schwarzschild slice and a single linear Bogovskii-based DEC annular gluing (requiring only $q > 1/2$ and $\mu, J \in L^1$). After smooth DEC corner gluing across $\Sigma_r$, outer-end gluing and bending to a rest-frame strict-DEC end of mass $m_3 < m_{\mathrm{ext}} + \delta/2$ with vanishing extrinsic curvature near infinity (using the Eichmair–Huang–Lee–Schoen density theorem and a second annular gluing), passage to a generalized exterior region, and solving the Jang equation via the Perron method, we apply the Hirsch–Kazaras–Khuri harmonic-function mass inequality while retaining both the Hessian term and the matter term $2(\mu - |J|)|\overline\nabla u^i|$. A self-contained Dong–Song level-set area bound encloses the region where three asymptotically linear harmonic functions deviate from an isometry behind a surface of area at most $A_0 = 2 \times 10^{12} \varepsilon^{-2} m^2$, independent of $r$. The relative isoperimetric inequality on $B_r$ then either loses only $O(A_0^{3/2} / r^3) \to 0$ of the dilute dust mass or produces a smooth connected enclosing surface in $\operatorname{int}(M_{\mathrm{ext}})$ of area at most $A_*(\delta)$.

## Files

- `proof.md` — Complete mathematical proof and verified references (Sections 1–9).
- `verify.py` — Standalone offline SymPy and exact-rational verification script (no user-level floating-point arithmetic, using exact `fractions.Fraction`, `sympy.Rational`, and symbolic SymPy; no randomness, no network or file I/O). It verifies all algebraic and differential-geometric identities, sign conventions, barrier formulas, sum-of-squares inequalities, exact rational constants, and error-budget inequalities (plus wrong-sign negative checks). The analytic PDE, geometric measure theory, and topological steps are proved in `proof.md` and are not formalized in `verify.py`.
- `check_output.txt` — Exact output of `verify.py` (our own standalone companion script; not an official problem checker).
- `log.md` — Work log covering prior-art/collision searches, attempted and discarded approaches, proof development, and verification runs.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons` (with placeholders and unchecked consent boxes).

## Reproduction

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0). From a directory containing `verify.py`, run:

```bash
python3 -W error -I -B verify.py
```

The output should match `check_output.txt` byte-for-byte (also verified under `-W error -I -B -O`, and under `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`, since `-I` ignores `PYTHONHASHSEED`).

## Sources Used

Full bibliographic details, DOIs, and inspection notes (arXiv LaTeX sources vs. abstracts/metadata) are in Section 9 of `proof.md`:

- McCormick (2024), arXiv:2401.05128v1 — https://arxiv.org/abs/2401.05128
- Ellithy, Kakkat, and McCormick (2026), arXiv:2611.33076v1 — https://arxiv.org/abs/2611.33076
- Andersson, Khuri, Mars, and Simon (2026), arXiv:2606.07781v2 — https://arxiv.org/abs/2606.07781
- Allen, Bryden, Kazaras, and Khuri (2025), arXiv:2504.10641v1 — https://arxiv.org/abs/2504.10641
- Dong and Song (2025), arXiv:2302.07414v3 — https://arxiv.org/abs/2302.07414
- Hirsch, Kazaras, and Khuri (2022), arXiv:2002.01534v3 — https://arxiv.org/abs/2002.01534
- Eichmair, Huang, Lee, and Schoen (2016), arXiv:1110.2087v2 — https://arxiv.org/abs/1110.2087
- Eichmair and Metzger (2016), arXiv:1205.4301v2 — https://arxiv.org/abs/1205.4301
- Eichmair (2013), arXiv:1206.2553v3 — https://arxiv.org/abs/1206.2553
- Eichmair (2010), arXiv:0805.4454v3 — https://arxiv.org/abs/0805.4454
- Eichmair (2009), arXiv:0711.4139v3 — https://arxiv.org/abs/0711.4139
- Costabel and McIntosh (2010), arXiv:0808.2614v2 — https://arxiv.org/abs/0808.2614
- Kazaras, Khuri, and Lin (2025), arXiv:2508.17585v1 — https://arxiv.org/abs/2508.17585
