# Scope and checks (PC-90728)

No complete milestone is claimed. The self-contained proof in `PROOF.md` yields $\nu([-e^{-T}, e^{-T}]) \le C T^{-5/3}(\log T)^{1/3}$, $\nu(\{0\}) = 0$, $D(E) \ge \pi E^3/30$ for $0 < E \le 1$, and $\nu([u, v]) \le \frac{3}{2}\log(v/u)$ for $0 < u < v$ (hence absolute continuity on $\mathbb{R}$). It gives no nontrivial constraint on the double-logarithmic exponent.

## Checks

`verify.py` is a finite exact-integer sanity check, not a proof. It enumerates all matchings through side length 4, checks the augmentation procedure, equality of full determinant signs for each feasible deletion set, an integer-weight instance of the Cauchy-Binet upper comparison at $\eta = 1/4$, and three-sided collar extensions for every feasible set with widths 1, 2, 3. It separately checks the one-side rounding rule on all binary strings through length 11 with widths 1 to 5 (20,470 scenarios) and checks seam locations in five reflected tilings. `check_output.txt` is the identical stdout from isolated regular and optimized Python runs with warnings treated as errors and empty stderr. An unexpected `--extra` argument exits with status 2.

## Obstacles to the full milestones

- A full perfect matching on a simply connected triangle with boundary omissions has a common determinant sign; a minor deleting interior vertices need not. Consequently the monomer-dimer estimate used here is an upper estimate only.
- A deterministic bond gauge $t_e \mapsto e^{d_e} t_e$ with any $d_e > 0$ pushes positive mass outside $[0, 1]$, so the relative entropy with respect to the product law is infinite.
- Corner-compatible reflection is needed for the zero-energy lower comparison; a fixed boundary pattern maximizing the mean log partition function works, with concentration and collar rounding controlling the cost relative to a free boundary.
- The alternating-path monomer-removal argument costs a constant per traversed layer, preventing triangles of side $T^q$ at energies $e^{-T}$ for arbitrary $q$. The final section of `PROOF.md` states a sufficient free-boundary monomer-excess bound that would remove this obstruction; it is not proved here.
