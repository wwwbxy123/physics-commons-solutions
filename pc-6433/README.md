# PC-6433 (`PC-006433`): Compact minimal surfaces away from the boundary of a static vacuum exterior

- **Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-6433
- **Claim:** `negative result` (disproof by counterexample, with complementary rigidity)
- **Official checker:** none (`verification: expert`)

## Result Summary

The answer to PC-6433 is **no**: a smooth three-dimensional asymptotically flat static vacuum exterior $(M, g, u)$ diffeomorphic to $\mathbb{R}^3 \setminus B_1(0)$, with $u > 0$ on $M$ (including $\partial M$), $u \to 1$ at infinity, $\operatorname{Hess}_g u = u \operatorname{Ric}_g$, and $\Delta_g u = 0$, need not have an interior free of closed minimal surfaces.

1. **Theorem 1 (Certified model minimal two-sphere, computer-assisted):** In the real-analytic (non-AF, incomplete) quadrupole Weyl static vacuum $(\mathbb{R}^3, g_*, u_*)$ with $U_*(\rho, z) = -z^2/2 + \rho^2/4$ and $k_*(\rho, z) = \rho^4/16 - \rho^2 z^2/2$, there exists a closed, real-analytic, embedded, axisymmetric, $z$-reflection-symmetric, unstable minimal two-sphere $\Sigma_* \subset \{\rho < 7/2,\, |z| < 3\} \subset B_5(0)$. Its hairpin and north-pole parameters $x_* = (\rho_p^*, z_p^*, z_1^*)$ satisfy $\|x_* - x_0\|_\infty < 10^{-13}$ (certified upper bound $[8.3298007 \times 10^{-14} \pm 4.88 \times 10^{-22}]$) for $x_0 = (3.38665240288419,\, 2.79216634796417,\, 0.31481196692194)$, with equatorial radius $\rho_{\mathrm{eq}}^* \in [2.02058263 \pm 5.97 \times 10^{-9}]$, $\operatorname{Area}_{g_*}(\Sigma_*) \in [22.1683 \pm 3.90 \times 10^{-5}]$, and nondegenerate matching Jacobians $\det J_\theta \in [15.933 \pm 3.31 \times 10^{-4}]$, $\det J_\rho \in [14.3581 \pm 8.15 \times 10^{-5}]$, and $\det D_y G(x_*, x_*; \widehat{U}_*) \in [-457.54 \pm 6.82 \times 10^{-3}]$.
2. **Theorem 2 ($C^3$-persistence and blow-up):** The sphere persists under sufficiently small $C^3([0, 16] \times [-4, 4])$ perturbations of $\widehat{U}_*(w, z)$ ($w = \rho^2$) and hence, by Weyl homothety rescaling, near any sufficiently strongly scaled nondegenerate axial local maximum of an axisymmetric harmonic potential (with a non-explicit threshold $\eta_0 > 0$).
3. **Theorem 3 (Asymptotically flat counterexamples):**
   - *(a) Closed-form round-ball exterior:* On $M = \mathbb{R}^3 \setminus B_{6/5}(0)$ with $U_\Lambda = \Lambda(-r^{-1} + \frac{7}{4} z r^{-3} - \frac{1}{2}(2z^2 - \rho^2) r^{-5})$ and explicit $k_\Lambda = \Lambda^2 k_0$, we have $0 < u_\Lambda < 1$ on $M$, all-order Schwarzschildean decay, and $m_{\mathrm{ADM}} = \Lambda > 0$. For all sufficiently large $\Lambda \ge \Lambda_0$ (non-explicit), $\operatorname{int}(M)$ contains a closed, real-analytic, embedded, axisymmetric, unstable, non-enclosing minimal two-sphere $\Sigma_\Lambda \subset B_{5\delta}(0, 0, 3/2)$ ($\delta = (8\Lambda/81)^{-1/2}$). Here $H_{\partial M}$ changes sign for large $\Lambda$.
   - *(b) Strictly mean-convex boundary:* Using a $C_c^2$ axial rod density $\Lambda \sigma_0$ on $[-1, 1]$ plus an unscaled negative tail $\sigma_{\mathrm{tail}, S}$ on $[-S - 1, -9]$ and excising a smooth slender capped cylinder $B_{\varepsilon, S}$ (with four smooth outward bumps over the four simple zeros of $1 + 2\Lambda \sigma_0$, enclosing the entire segment $[-S - 1, 1]$ including any conical strut on $(-9, -1)$), there exist $\Lambda > 10^4$, $\varepsilon \in (0, 1/10]$, and $S > 10$ (non-explicit) such that $M_{\varepsilon, S} = \mathbb{R}^3 \setminus B_{\varepsilon, S} \cong \mathbb{R}^3 \setminus B_1(0)$ has $0 < u_{\Lambda, S} < 1$ on $M_{\varepsilon, S}$, $m_{\mathrm{ADM}} \ge \frac{32}{45}\Lambda + \frac{S - 10}{4} > 0$, $H_{\partial M_{\varepsilon, S}} > 0$ everywhere (normal pointing into $M_{\varepsilon, S}$), and a closed, real-analytic, embedded, axisymmetric, unstable, non-enclosing minimal two-sphere $\Sigma_{\Lambda, S} \subset \{z > 5/4\} \subset \operatorname{int}(M_{\varepsilon, S})$.
4. **Propositions 4 and 5 (Complementary rigidity):** Assuming $|g_{ij} - \delta_{ij}| + |x|\,|\partial_k g_{ij}| \to 0$ and $u > 0$ on $M$, every $\bar{g} = u^{-2} g$ distance-minimizing curve from a closed immersed minimal surface in $\operatorname{int}(M)$ to a large coordinate sphere $S_R$ hits $\partial M$. Thus no closed immersed minimal surface separates $\partial M$ from infinity, none exists when $u A_{\partial M} < (\partial_\nu u) g|_{T\partial M}$ on $\partial M$, and none exists if $(M, g, u)$ admits a smooth compact static NEC fill-in ($\widehat{u} > 0$ inside, $\widehat{u} = 0$ on any remaining boundary). Moreover (with $u \to 1$), no closed immersed surface in $\operatorname{int}(M)$ is totally geodesic, and every closed two-sided (equivalently, orientable) immersed minimal surface — in particular every closed embedded one — is unstable. Stability of one-sided (non-orientable) immersed minimal surfaces, genus $\ge 1$ examples, outer-minimizing or $K_{\partial M} \ge H_{\partial M}^2 / 4$ boundaries, and non-static $R_g \ge 0$ fill-ins remain open.

## Method

For an axisymmetric Weyl metric, the minimal-surface ODE is $\rho' = \cos\theta$, $z' = \sin\theta$, $\theta' = -\psi_\rho \sin\theta + \psi_z \cos\theta$ with $\psi = \log\rho + k - 2U$. Shooting forward from the axis into the $k_* \ll 0$ valley is severely unstable, whereas shooting bidirectionally from the hairpin $(\rho_p, z_p)$ ($\theta = \pm \pi/2$) to $\rho = 1/2$ and $z = 0$ is contracting. The axis segment $\rho \in [0, 1/2]$ is certified by a Banach contraction in $w = \rho^2$ on the complex disk $|w| \le 1/4$ (order-$20$ Taylor polynomial with exact rational majorants); the two ODE segments are certified by validated Taylor integration with Lohner-QR basis propagation and interval-Newton Poincaré crossings at 160-bit `arb` precision; existence, uniqueness, and nondegeneracy follow from a Krawczyk/Banach contraction on $X = x_0 + [-10^{-10}, 10^{-10}]^3$. A $6 \times 6$ block-diagonalization, Banach-contraction perturbation, and Weyl scaling yield Theorems 2 and 3.

## Contents

- `proof.md` — complete proof, Section 1.3 per-statement prior-art comparison table, scope/limitations, and bibliography.
- `verify.py` — standalone offline verifier (exact `fractions.Fraction`, SymPy, and 160-bit `python-flint` `arb`; zero float literals, zero `float()` calls, zero `assert` statements).
- `check_output.txt` — exact stdout of `verify.py` (`ALL 187443 CHECKS PASSED.`).
- `log.md` — UTC-timestamped work log.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Requires Python 3.13 (tested with 3.13.18), `python-flint` 0.9.0, and `sympy` 1.14.0 (no network access, no input files). From this directory:

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py > run_output.txt
cmp run_output.txt check_output.txt
```

Expected runtime is roughly 30–50 seconds on a single CPU core, with exit code 0, empty stderr, and output byte-identical to `check_output.txt` (48 lines, 3,072 bytes, ending in `ALL 187443 CHECKS PASSED.`).

## Primary Sources

Directly opened primary papers (full bibliography and separation of unopened classics [13]–[16] in `proof.md`): Anderson (arXiv:1903.03822v1, arXiv:2308.01202v1), Miao (arXiv:gr-qc/0504081v1), Huang–Martin–Miao (arXiv:1706.03734v2), Galloway–Miao (arXiv:1412.1062v4), Colombo–Freitas–Mari–Rigoli (arXiv:2412.05238v3), Carrasco–Mars (arXiv:0711.1299v2, arXiv:1105.3245v1), Mars–Reiris (arXiv:1206.0607v1), Chruściel (arXiv:gr-qc/0402087v2), plus unrefereed preprints cited only for context and never used as premises: Rocha de Farias (arXiv:2611.32478v1) and An–Huang (arXiv:2609.28101v1).
