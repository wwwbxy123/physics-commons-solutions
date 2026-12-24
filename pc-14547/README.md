# PC-14547: Partial Results on Nonlinear $L^2$ Vorticity Instability under Arnold's Positive Criterion

**Problem:** PC-14547 (PC-014547) — Nonlinear $L^2$ vorticity instability under Arnold's positive criterion  
**Problem page:** https://openrsi.foundation/openrsi-physics/#commons/p/PC-14547  
**Claim:** `partial result` (the full yes/no question remains open)

## Summary

On a smooth bounded simply connected planar domain $\Omega$, consider the unforced 2D incompressible Euler equations and a smooth steady state $u_* = \nabla^\perp \psi_*$ with $\psi_*|_{\partial\Omega} = 0$, $\omega_* = \Delta \psi_*$, and $\nabla \omega_* = M \nabla \psi_*$ for $0 < c \le M(x) \le C < \infty$, with no global relation $\omega_* = F(\psi_*)$ assumed. PC-14547 (Question 1.3 of Elgindi and Huang, arXiv:2604.12962v2) asks whether such a $\psi_*$ can be nonlinearly Lyapunov unstable in $L^2(\Omega)$ vorticity under smooth initial data with arbitrarily small $\|\omega_0 - \omega_*\|_{L^2(\Omega)}$ and uniformly bounded $\|\omega_0 - \omega_*\|_{L^\infty(\Omega)}$.

We do **not** settle the full yes/no question. Instead, `proof.md` proves six theorems constraining both directions (without relying on any theorem of the unrefereed preprint arXiv:2604.12962v2; the only external non-textbook dependency is Theorem 1.1 of [4] for the real-analytic sufficient condition in Theorem 2(1)):

1. **Theorem 1 (Sign, regularity, and level sets):** Without assuming $\psi_*$ is Morse or $M$ is measurable, $\omega_*|_{\partial\Omega} \equiv w_b$; if $w_b = 0$ then $\psi_* \equiv 0$; if $w_b > 0$ then $0 < \omega_* < w_b$, $\psi_* < 0$, $M$ admits a unique representative $\widetilde{M} \in C^\infty(\overline{\Omega})$ with $\nabla^\perp \psi_* \cdot \nabla \widetilde{M} = 0$, regular sublevel components are smooth Jordan domains, and a global $\omega_* = F(\psi_*)$ exists iff $\omega_*$ and $\psi_*$ are comonotone (with slopes of $F$ in $[c, C]$).
2. **Theorem 2 (Defect bound, global stability, and Killing-unimodal domains):** Any $L^2$ instability threshold obeys $\varepsilon_0 \le \min\bigl(2C \inf_f \|f(\omega_*) - \psi_*\|_{L^2(\Omega)},\, (C - c)\|\psi_*\|_{L^2(\Omega)}\bigr)$ (over $f$ with slopes in $[1/C, 1/c]$). Global $\omega_* = F(\psi_*)$ (including $c = C$, at most one local extremum, or real-analytic $\psi_*$ via [4]) implies global nonlinear $L^2$ stability for all Yudovich data. On every Killing-unimodal domain, every nontrivial $\psi_*$ has a unique, nondegenerate critical point and is globally $L^2$-stable; this covers all smooth bounded convex domains (arbitrary zero-curvature sets) and domains in $\{x > 0\}$ (up to rigid motion) with convex image under $(x, y) \mapsto (\frac{1}{2}(x^2 + y^2), y)$, including an explicit non-star-shaped crescent $\Omega_C$.
3. **Theorem 3 (Long-time $L^2$ stability):** Without the Morse assumption, every Yudovich perturbation with $\|\omega_0 - \omega_*\|_{L^2} = \varepsilon > 0$ and $\|\omega_0 - \omega_*\|_{L^\infty} \le K$ remains $O(\varepsilon)$ in $L^2$ for $|t| \le c_0 \varepsilon^{-1}(1 + \log(K_*/\varepsilon))^{-1/2}$, where $K_* = (K + 2\|\omega_*\|_{L^\infty})|\Omega|^{1/2}$.
4. **Theorem 4 (Coadjoint-orbit non-minimality and constant-energy escape):** For every non-global $\psi_*$, $\omega_*$ is neither a local minimizer nor a local maximizer of kinetic energy $E$ on the smooth Hamiltonian coadjoint orbit $\mathcal{O}_{\omega_*}$ in $L^p$ ($1 \le p < \infty$) or $W^{s,p}$ ($0 < s < 1$, $sp < 1$), and is not a local minimizer on the rearrangement class $\mathcal{R}(\omega_*)$ in $BV$. Moreover, smooth compactly supported Hamiltonian isotopies escape to $\|\omega(1) - \omega_*\|_{L^2} \ge \varepsilon_0 > 0$ at constant energy $E(\omega(\tau)) \equiv E(\omega(0))$ from $C^k$-small data in $\mathcal{O}_{\omega_*}$ with $\sup_\tau \|\nabla \omega(\tau)\|_{L^p} \le D_p \varepsilon^{-2(1 - 1/p)}$ ($p \in (1, \infty]$), and at exact energy $E(\omega(\tau)) \equiv E(\omega_*)$ from $L^2$-small data in $\mathcal{O}_{\omega_*}$. These paths are not 2D Euler solutions; they show that energy and smooth Hamiltonian coadjoint-orbit invariants alone cannot establish $L^2$ stability.
5. **Theorem 5 (Merge-tree energy--Casimir functional and filamentation barriers):** For every nontrivial $\psi_*$ with finitely many critical points, a telescoping merge-tree functional $H(\omega) \asymp \|\omega - \omega_*\|_{L^2}^2$ gives an exact inter-lobe transport identity, a separatrix $C^0$ barrier, a collared macroscopic transport bound and collar-only stability time independent of $\|\nabla(1/\widetilde{M})\|_{L^\infty}$, strict local minimality of $E$ on $\mathcal{O}_{\omega_*}$ in $W^{1,p}$ ($p > 1$) and $C^\alpha$ ($\alpha \in (0, 1]$) (and, when collared, also in $L^\infty$, $W^{1,1}$/$BV$, and $W^{s,p}$ for $sp > 1$), and mandatory $W^{1,p}$ gradient inflation for any smooth 2D Euler escape: with $\theta = 1 - 1/p$, $\sup \|\nabla \omega\|_{L^p} > c_* \varepsilon^{-4\theta^2/(1 + 2\theta)}$ in general, and $> c_*' \varepsilon^{-2\theta}$ when $\|\nabla \omega_0\|_{L^2} \le M_0$ or $\|\omega_0 - \omega_*\|_{L^\infty} \le \gamma_*/16$ in the collared case (matching Theorem 4(2)), and up to an arbitrarily small exponent loss $\eta > 0$ in the general (possibly collarless) case (replacing $\gamma_*/16$ by $M_0 \varepsilon^\nu$ for any $\nu > 0$).
6. **Theorem 6 (Neumann-oval examples and sharpness of $p > 1$, $\alpha > 0$):** On every Neumann oval $\Omega_q = f_q(\mathbb{D})$, $f_q(z) = z/(1 - qz^2)$, $q \in (\sqrt{2} - 1, 1)$, the torsion function $\psi_q$ is Morse with three critical points, and a direct Banach contraction yields both collared and collarless smooth Morse non-global steady states. For the collarless family, $\omega_*$ is not a local minimizer of $E$ on $\mathcal{O}_{\omega_*}$ in $W^{1,1}(\Omega_q) \cap C^0(\overline{\Omega}_q)$.

## Method

The proofs combine: (i) an elementary Newtonian-potential/Poincaré positivity argument and Hadamard division for $\widetilde{M} \in C^\infty(\overline{\Omega})$; (ii) a 2D logarithmic-polar Carleman estimate and an interior Jordan-curve orientation-reversal argument on nodal lines of Killing derivatives $X_\theta \cdot \nabla \psi_*$; (iii) Lagrangian differentiation of the quadratic Arnold functional with a logarithmic 2D Biot--Savart bound; (iv) an area-preserving Fermi strip, an explicit dumbbell-rotation Hamiltonian swap with a $\mu$-independent vertical total-variation bound, and a geometric-siphon/disjoint-ballast implicit-function-theorem construction; (v) a telescoping merge-tree energy--Casimir functional with infinite-order sibling matching, coarea collar-crossing, 2D-to-1D $W^{s,p}$ slicing with dyadic Morrey, and a connected-component bootstrap; and (vi) a unified $C^{2,1/2}$ Banach contraction and Schauder bootstrap on $\Omega_q$.

## Contents

- `proof.md` — Complete statements, proofs, open questions, and references.
- `verify.py` — Standalone offline verification script (Python standard library, SymPy, and `python-flint` `arb` ball arithmetic).
- `check_output.txt` — Exact stdout of `verify.py` (this problem has no official checking program).
- `log.md` — UTC-timestamped work log and prior-art search record.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders for submitter metadata).

## Verification and Reproduction

`verify.py` checks the exact algebraic, symbolic, rational, discrete merge-tree (4-leaf crossing tree with telescoping, Bregman coercivity, transport identity, and lobe permutation), geometric-siphon, and certified-interval (`arb`, 128-bit precision) inequalities in Theorems 1--6. It contains zero user-level float literals, zero integer true divisions, zero `assert` statements (using `require()` raising `RuntimeError` unless `type(cond) is bool` and `cond is True`), and performs no network or filesystem I/O. Note that SymPy may invoke internal numerical routines inside general simplifiers; all transcendental inequalities are certified directly via `python-flint` `arb`. `verify.py` does **not** formally verify the analytic PDE proofs in `proof.md`.

Tested with Python 3.13.18, SymPy 1.14.0, and `python-flint` 0.9.0. Run in a directory containing `verify.py`:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

All four runs produce output byte-identical to `check_output.txt` (`ALL CHECKS PASSED (3956 checks)`).

## Sources Used

All four sources were inspected via their arXiv PDFs (publisher PDFs were not opened); Crossref `filter=updates:` returned 0 updates for [2]--[4] on 2026-12-24.

- [1] T. M. Elgindi and Y. Huang, *On the flexibility of 2D Euler steady states*, arXiv:2604.12962v2 (2026, unrefereed preprint), https://arxiv.org/abs/2604.12962
- [2] A. Izosimov and B. Khesin, *Characterization of steady solutions to the 2D Euler equation*, arXiv:1511.05623v1 (2015), *Int. Math. Res. Not.* (online 2016, rnw230), https://arxiv.org/abs/1511.05623 (DOI: 10.1093/imrn/rnw230)
- [3] F. De Regibus, M. Grossi, and D. Mukherjee, *Uniqueness of the critical point for semi-stable solution in $\mathbb{R}^2$*, arXiv:2004.11330v1 (2020), *Calc. Var. Partial Differential Equations* 60(1), 25 (2021), https://arxiv.org/abs/2004.11330 (DOI: 10.1007/s00526-020-01903-5)
- [4] T. M. Elgindi, Y. Huang, A. R. Said, and C. Xie, *A Classification Theorem for Steady Euler Flows*, arXiv:2408.14662v2 (2026), *Duke Math. J.* 175(16), 3069--3103 (2026), https://arxiv.org/abs/2408.14662 (DOI: 10.1215/00127094-2025-0087)
