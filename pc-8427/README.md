# PC-8427: Nonexistence Results for Stationary Nonrotating Electrovacuum Black Holes of Mixed Degeneracy

**Problem:** PC-8427 — Existence of stationary nonrotating electrovacuum black holes of mixed degeneracy (`https://openrsi.foundation/openrsi-physics/#commons/p/PC-8427`)  
**Claim:** `partial result`  
**Official checker:** None (`verification: expert`; `no checking program for this problem`).

## Summary of Results

We study four-dimensional, asymptotically flat, $I^+$-regular, stationary source-free Einstein–Maxwell spacetimes $(\mathcal{M}, g, F, k)$ ($\Lambda = 0$, $\mathcal{L}_k F = 0$, no global vector potential $F = dA$ assumed, arbitrary individual dyonic charges $(Q_i, P_i)$) whose future event horizon has $N \ge 2$ nonrotating connected components of mixed surface-gravity type (at least one degenerate with $\kappa_i = 0$ and at least one nondegenerate with $\kappa_i > 0$), without assuming staticity or global axial symmetry a priori.

1. **Theorem 1 (Real-analytic electrovacuum extremal rigidity; all $N \ge 2$).** If $(\mathcal{M}, g, F, k)$ is real-analytic and at least one degenerate component has a non-exact near-horizon rotation $1$-form $h_0$ (equivalently, the Colling–Katona–Lucietti Killing field $J = \Gamma h_0^\sharp + D\Gamma$ is nonzero), then $J$ extends to a global $\mathbb{R} \times U(1)$ isometric action on the domain of outer communications $\mathcal{D}$ preserving $F$ (proving the electrovacuum assertion left unproved in Huang–Li–Zhu, arXiv:2611.03766v1, Remark 4.1). Combining this with explicit verification of hypotheses (A1)–(A4) of Han–Khuri–Weinstein–Xiong (arXiv:2609.11140v1, Definition 2.1 and Theorem 1.1) for arbitrary dyonic charges excludes all such spacetimes. Hence every degenerate component must have the static extremal Reissner–Nordström near-horizon geometry ($h_0 = 0$, round $S^2$ of radius $r_i = \sqrt{Q_i^2 + P_i^2} > 0$).
2. **Theorem 2 (Smooth $2 \times 2$ Sudarsky–Wald obstruction and strict BPS gap; all $N \ge 2$).** In the smooth class, $M > \sum_{i=1}^N m_i > 0$ and the real $2 \times 2$ Sudarsky–Wald matrix $W = \sum_{i=1}^N (\Phi_{E,i}, \Phi_{B,i})^T (Q_i, P_i)$ is symmetric with $\operatorname{tr} W = M - \sum_{i=1}^N m_i$ and must be strictly positive definite (otherwise a duality rotation yields staticity and Chruściel–Tod, arXiv:gr-qc/0512043v2, Theorem 1.1, excludes mixed degeneracy). This excludes collinear charges (already noted in sibling submission #4513 on PC-1678), collinear horizon potentials, and any configuration with $\det W \le 0$. Moreover, if every degenerate component has the static extremal Reissner–Nordström near-horizon geometry, then $M > \sqrt{Q^2 + P^2}$ strictly.
3. **Theorem 3 (Two-component real-analytic nonexistence; $N = 2$, arbitrary dyonic charges).** No real-analytic mixed-degeneracy nonrotating electrovacuum black hole spacetime exists with $N = 2$ horizon components (one degenerate, one nondegenerate, arbitrary possibly non-collinear dyonic charges, and arbitrary $|\Phi_1|, |\Phi_2|$), provided no interior point $p \in \mathcal{D}$ simultaneously satisfies $f(p) = 0$, $df(p) = 0$, and $|\Phi(p)| > 1$ (where $f = -g(k, k)$ and $\Phi = \Phi_E + i\Phi_B \to 0$ at infinity). This holds automatically whenever $\mathcal{D}$ has no ergoregion, or $0$ is a regular value of $f|_{\mathcal{D}}$, or $|\Phi| \le 1$ on $\{f = 0\} \cap \mathcal{D}$.

## What Remains Open

- $N \ge 3$ non-collinear dyonic mixed-degeneracy equilibria with every degenerate near-horizon geometry static extremal Reissner–Nordström ($J = 0$) and $W > 0$.
- For $N = 2$, the degenerate interior ergosurface corner where some $p \in \mathcal{D}$ has $f(p) = 0$, $df(p) = 0$, and $|\Phi(p)| > 1$.
- Removing real analyticity in Theorems 1 and 3 (the PC-8427 statement permits assuming real analyticity).

## Method

- **Theorem 1:** Automatic real analyticity of $\mathcal{H}_i^+$ via $\Phi$ (when $Q_i^2 + P_i^2 > 0$) or $f$ and the twist $1$-form $w$ (for extremal Kerr, including $\cos^2\theta = 2\sqrt{3} - 3$); real-analytic gauge-fixed cross-section with constant $\operatorname{tr}_{\gamma_0}\gamma_1$; near-horizon scaling induction with a global perturbation potential $A^{(m)}$; and an exact covariant coupled Einstein–Maxwell Lee–Wald symplectic flux identity giving $(2m+1)\int_S (|\mathcal{L}_J Q_1|^2 + 8|\mathcal{L}_J a_1|^2)\,dA = 0$.
- **Theorem 2:** Divergence-theorem integration of the $2 \times 2$ Sudarsky–Wald identity on the maximal Cauchy slice of #4513 (with a decaying-height sharpening at infinity from $g_{0i} = O_\infty(r^{-7/4})$), plus doubling across the nondegenerate bifurcation spheres and solving the Gibbons–Hull Dirac equation on the resulting manifold with two asymptotically flat ends and $2 N_d$ asymptotically cylindrical ends.
- **Theorem 3:** A regular four-dimensional $U(2,1)$ Harrison–Ehlers transform (no division by $f$); an unconditional NUT-free curve and no-closed-loop lemma in the $U(1,1)$ orbit (valid for all $|\Phi_1|$) coupled with maximal-slice continuation to produce a sequence $q_n \to 0^+$ with $M_q - |Z_q| = O(q^2)$; a Smarr-excess estimate and Randers–McShane gluing onto $\{t_M = C_q\}$ at large radius; outward/inward weighted spinor integration yielding a nonzero limiting $\hat\nabla_0$-parallel spinor on the outer slice; and a self-contained four-dimensional Killing-spinor / Tod-map / Israel–Wilson–Perjés dichotomy (Bertotti–Robinson vs. $\dim_{\mathbb{H}} = 1$) lifting a commuting second Killing field back to $(g, F)$ via $\mathbf{M}_0^{-1}$.

## Dependencies and Earlier Submissions

- Builds on accepted sibling submission #4513 on PC-1678 (B. Chen, `https://github.com/OpenRSI-Foundation/physics-commons/issues/4513`, commit `1ea17aa09eeaeaba51a145dc6d453b6380c564dc`) for the existence and end asymptotics of the smooth maximal Cauchy slice.
- Relies on the unrefereed 2026 preprint arXiv:2609.11140v1 (Theorem 1.1, listed as the settled axisymmetric part in the PC-8427 catalog) for the final axisymmetric exclusion in Theorems 1 and 3. The rigidity half of Theorem 1 does not use arXiv:2609.11140v1.
- Adapts compactness, continuation, and spinor ideas from arXiv:2610.09729v1, arXiv:2611.16853v1, and arXiv:2608.24843v1, with self-contained proofs given in `proof.md`. See `proof.md` Section 1.4 and Section 9 for the full dependency table and all 15 references (plus the list of standard background theorems invoked without separately opening their primary texts).

## Package Contents

- `proof.md` — Complete proof of Theorems 1, 2, and 3, dependency table, and references.
- `verify.py` — Standalone offline exact symbolic verifier (Python 3.10+ stdlib `sys` and `sympy` only; zero floating-point literals, zero `assert` statements, all checks via `require()` raising `RuntimeError`).
- `check_output.txt` — Exact stdout of `verify.py` (`ALL CHECKS PASSED (481 exact checks)`, byte-identical under `-I -B` and `-I -B -O`).
- `log.md` — Chronological UTC work log.
- `issue_draft.md` — Draft GitHub solution issue for `OpenRSI-Foundation/physics-commons`.
- `README.md` — This file.

## Reproduction

Run offline in a clean directory containing `verify.py` (tested with Python 3.13.18 and SymPy 1.14.0):

```bash
python3 -I -B verify.py
python3 -I -B -O verify.py
```

Both commands should exit with status `0` and produce output matching `check_output.txt` (with the `Python` and `SymPy` version string matching the runtime environment).
