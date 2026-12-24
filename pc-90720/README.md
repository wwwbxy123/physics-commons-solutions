# PC-90720 (#5708): Bretherton's Law in a Capillary Tube

## Summary of Result

This package resolves the steady axisymmetric free-boundary Stokes problem for a semi-infinite bubble of negligible viscosity moving through a liquid-filled circular capillary tube $T = \{r < 1\}$ at small capillary number $\mathrm{Ca} = \mu U / \gamma > 0$:

- **Statement (E) is proved, and statement (L) is disproved (`PROOF.md`, Theorem 1).** For all sufficiently small $\mathrm{Ca} > 0$, there exists a $C^\infty$ axisymmetric swirl-free solution carrying a single steady liquid collar (modeled on one period of a Delaunay unduloid) behind the hemispherical nose, whose uniform trailing film thickness satisfies $h_\infty(\mathrm{Ca}) / (3\mathrm{Ca})^{2/3} = \alpha_1 + O(\mathrm{Ca}^{1/9})$ with certified enclosure $\alpha_1 \in [0.90734923, 0.90785551]$, strictly exceeding the Bretherton constant $\kappa \in [0.64303711, 0.64304220]$. Thus $h_\infty(\mathrm{Ca}) \to 0$ as $\mathrm{Ca} \to 0^+$ (so (E) holds), while $h_\infty(\mathrm{Ca}) / (3\mathrm{Ca})^{2/3} \to \alpha_1 \ne \kappa$ along every sequence $\mathrm{Ca}_n \to 0^+$ on this branch (so (L) is false).
- **Classical uncollared branch (`PROOF.md`, Theorem 2).** The same fixed-point construction without the collar yields, for all sufficiently small $\mathrm{Ca} > 0$, a $C^\infty$ solution obeying $h_\infty^{(0)}(\mathrm{Ca}) / (3\mathrm{Ca})^{2/3} = \kappa + O(\mathrm{Ca}^{1/9})$.

The ODE constants and matching enclosures used in Theorem 1 (Lemma 3.3) are certified via outward-rounded 45-digit decimal interval arithmetic in `verify.py` (standard library only, no external dependencies), combined with an analytic nondegeneracy proof (Lemma 3.2).

## Method

Setting $\varepsilon = (3\mathrm{Ca})^{1/3}$ and $\tau_* = \varepsilon^{2/3}$, the free-boundary Stokes problem is decoupled into a two-map fixed-point equation $\mathcal{T}(\mathcal{S}(f)) = f$ on a weighted Hölder space $Y$ for the tangential derivative $f$ of the non-lubrication normal-stress remainder:

1. $\mathcal{S}$ solves the perturbed cylindrical Reynolds--Young--Laplace ODE across four matched pieces (film/first meniscus, Delaunay-unduloid collar, convex second neck, and spherical nose cap) using an exact axisymmetric curvature first integral, yielding an $O(\varepsilon)$-Lipschitz map (Section 4).
2. $\mathcal{T}$ solves the linear axisymmetric Stokes problem with no-slip on $\{r = 1\}$ and kinematic plus zero-tangential-stress boundary conditions on $\Sigma$, controlled via a composite divergence-free stream-function ansatz, a uniform weighted Korn inequality, Bogovskii-free stream-function-weighted energy localization, self-contained curved-$C^{3,\gamma}$ Stokes Schauder estimates (via even/odd reflection and [4]) and $H^1 \to C^{2,\gamma}$ regularity via smooth mollification and tangential difference quotients, and an axisymmetric 3D Piola pullback, yielding an $O(1)$-Lipschitz map (Section 5).
3. The unique fixed point is bootstrapped from $C^{3,\gamma}$ to $C^\infty$ up to the nose (and to exponential decay of all derivatives $h^{(m)}(z) \to 0$ as $z \to -\infty$) by tangential difference quotients, Giaquinta iteration with an $m$-independent smallness threshold on $\mathrm{Ca}$, and direct normal-derivative elimination in cylindrical and nose-graph coordinates (Section 6).

## Contents

- `PROOF.md`: Complete proof of Theorems 1 and 2, including a relation-to-earlier-work section, ODE matching, Stokes regularity and Lipschitz estimates, $C^{3,\gamma} \to C^\infty$ bootstrap, and verified references.
- `verify.py`: Standalone Python 3 verification script (zero `assert` statements) certifying the enclosures of $\kappa$, $\beta$, $\kappa\beta$, the analytic nondegeneracy inequality, the unique single-collar matching point $(M_*, a_*)$ in $[3.899, 3.902] \times [0.7794, 0.7798]$, $\alpha_1$, $B_+^*$, $\kappa_1^*$, $R_{\min}^*$, the unduloid period lower bound $L_{\mathrm{und}}(\kappa_1^*) > 0.81$, the unstable-manifold contraction bounds, and the exact $g_{\mathrm{cyl}}(h)$ series coefficients. Ends by printing `VERIFIED`.
- `check_output.txt`: Exact deterministic stdout produced by `verify.py`.
- `log.md`: Timestamped development log, failed attempts and corrections, and SHA-256 provenance record for the input problem statement and all opened external sources.

## Sources

Full bibliographic verification and SHA-256 digests are recorded in `log.md`:

1. F. P. Bretherton, "The motion of long bubbles in tubes", *J. Fluid Mech.* **10** (1961), 166--188, `https://doi.org/10.1017/S0022112061000160` (Crossref metadata record and abstract only; full paywalled article not opened).
2. P. Favreau, A. Duchesne, F. Zoueshtiagh, and M. Baudoin, "Motion of Long Levitating Drops in Tubes in an Anti-Bretherton Configuration", *Phys. Rev. Lett.* **125**, 194501 (2020), `https://doi.org/10.1103/PhysRevLett.125.194501`, `https://arxiv.org/pdf/2002.12839v1` (full arXiv PDF opened).
3. M. Costabel and A. McIntosh, "On Bogovskiĭ and regularized Poincaré integral operators for de Rham complexes on Lipschitz domains", *Math. Z.* **265** (2010), 297--320, `https://doi.org/10.1007/s00209-009-0517-8`, `https://arxiv.org/pdf/0808.2614v2` (full arXiv PDF opened).
4. D. Breit, "A Schauder theory for the Stokes equations in rough domains", *Indiana Univ. Math. J.* **74** (2025), 835--859, `https://doi.org/10.1512/iumj.2025.74.60363`, `https://arxiv.org/pdf/2304.06311` (`arXiv:2304.06311v3`; full arXiv PDF opened).

## Reproducing the Verification

Run with an isolated Python 3 interpreter (standard library only; single-threaded, minimal memory, ~10--15 s):

```sh
env -i PATH=/usr/bin:/bin python3 -I -B -W error verify.py
env -i PATH=/usr/bin:/bin python3 -I -B -W error -O verify.py
```

Both outputs end with `VERIFIED` and match `check_output.txt` byte-for-byte. Passing any command-line argument exits with status `2`.
