# PC-14124: Sharp Asymptotic Falloff for Minkowski Rigidity Without Assuming Spin

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-14124
Claim: `partial result` (unconditional for $5 \le n \le 7$; conditional on the smooth spacetime positive mass inequality for $n \ge 8$; sharpness unconditional for all $n \ge 5$).

## Summary of Result

Let $(M, g, K)$ be a connected, complete, boundaryless, one-ended asymptotically Euclidean initial data set in spatial dimension $n \ge 5$ (no spin or orientability assumption) with $(g - g_E, K) \in C^{2,\alpha}_{-q}(M) \times C^{1,\alpha}_{-q-1}(M)$ ($0 < \alpha < 1$), $\mu, J \in L^1(M)$, and $\mu \ge |J|_g$. In the ADM range $q > (n-2)/2$, the sharp condition on $q$ for $E = |P|$ to force a proper $C^{3,\alpha}_{\mathrm{loc}}$ isometric embedding into $(\mathbb{R}^{1,n}, \eta_{\mathrm{Mink}})$ inducing $(g, K)$ is
$$q > \max\!\left(\frac{n-2}{2},\, n - 3 - \alpha\right),$$
namely $q > n - 3 - \alpha$ when $n \ge 6$ or when $n = 5$ and $0 < \alpha < 1/2$, and the entire ADM range $q > 3/2$ when $n = 5$ and $1/2 \le \alpha < 1$.

- **Unconditional ($5 \le n \le 7$, Theorem 1.1):** Both sufficiency and necessity hold unconditionally for arbitrary connected topology (including non-spin and non-orientable manifolds), using only refereed theorems ([EHLS16], [HL20], [LLU22], [HL24], [HZ25]). Whenever $E = |P|$ (for any $q > (n-2)/2$), $M$ is $C^2$-diffeomorphic to $\mathbb{R}^n$ (hence spin); whenever $E = 0$ (for any $q > (n-2)/2$), $(M, g, K)$ embeds into Minkowski spacetime. The same holds under the weaker unit-ball weighted Hölder norm of [HL24, Appendix A]; in the little-Hölder closure $c^{2,\alpha}_{-q} \times c^{1,\alpha}_{-q-1}$, the endpoint $q = n - 3 - \alpha$ also forces Minkowski rigidity.
- **Conditional ($n \ge 8$, Theorem 1.1):** All of the same conclusions hold conditional solely on Hypothesis $(\mathrm{PMT}_\infty(M))$: the inequality $E \ge |P|$ for smooth ($C^\infty$), strict-DEC, harmonic-asymptotics initial data on $M$ with $(\check{g} - g_E, \check{K}) \in C^{\ell,\beta}_{2-n} \times C^{\ell-1,\beta}_{1-n}$, $\check{\mu} \in C^{\ell,\beta}_{-n-2}$, and compactly supported $\check{J}$ (matching [HKLZ26, Definition 3.5] for all $\ell \ge 6$, $q_* \in ((n-2)/2, n-2)$, $q_0 = 2$; if $M$ is non-orientable and an orientable-only PMT is invoked, it is needed on the two-ended orientable double cover). Because [HKLZ26] is an unrefereed preprint, $n \ge 8$ is not claimed unconditionally.
- **Sharpness (all $n \ge 5$, Theorem 1.2):** Unconditionally, whenever $n - 3 - \alpha > (n-2)/2$, there exists a smooth, complete initial data set $(\mathbb{R}^n, g, K)$ embedded in a nontrivial pp-wave spacetime with $(g - \delta, K) \in C^{2,\alpha}_{-(n-3-\alpha)} \times C^{1,\alpha}_{-(n-2-\alpha)}$, compactly supported nonzero $\mu = |J|_g$, and $E = |P| > 0$, which cannot embed into Minkowski spacetime.

## Method

1. **Hamiltonian, smooth-PMT reduction, and Lagrange multiplier (Section 2):** Reduce weights to $(q', \alpha')$, prove $C^1$ regularity of the regularized modified Regge–Teitelboim Hamiltonian and $(E, P)$ continuity under $L^1$ matter convergence, reduce the $C^{2,\alpha'} \times C^{1,\alpha'}$ ($L^1$-matter) PMT to $(\mathrm{PMT}_\infty(M))$ via [HL20, Lemma 4.2], [LLU22, Theorem 3.1], an exterior dyadic-ball Schauder bootstrap, and interior mollification, and obtain a $C^{2,\alpha'}$ lapse-shift $(N, X) = (2f, X)$ solving $(D\Phi_{(g,\pi)})^*(f, X) = 0$.
2. **DEC-cone variation (Section 3):** Directly perturb $\Phi_{(g,\pi)}$ inside the DEC cone to obtain $N \ge |X|_g$, $N > 0$, $\mu = |J|_g$, and $N J + |J|_g X = 0$ at $C^{2,\alpha'} \times C^{1,\alpha'}$ regularity (avoiding $C^5 \times C^4$ and $C^3 \times C^2$).
3. **Papapetrou–Maxwell divergence identity (Section 4):** On the $C^{2,\alpha'}$ null-dust Killing development, $\operatorname{Ric}_{\mathbf{g}}(\mathbf{Y}, \cdot) \equiv 0$ yields a classical nonnegative divergence identity forcing $\eta = N^2 - |X|_g^2 \equiv 1 - |b|^2$ (and $dX^\flat = \beta \wedge X^\flat$ with $\beta = N^{-1} Q^\flat$ when $|b| = 1$). This completely avoids the unrefereed preprint [HH25] and its weighted matter-decay hypothesis $(\mu, J) \in C^{0,\alpha}_{-n-\epsilon}$; Remark 4.3 also records an explicit counterexample to [HH25, Theorem 4] as stated.
4. **Global flow continuation (Section 5):** Using a radial Frobenius lemma and a leafwise maximum principle for $\beta = N^{-1} Q^\flat$ along the flow of $Z = X/N^2$, prove $Q \equiv 0$, $dX^\flat \equiv 0$, and $M \cong_{C^2} \mathbb{R}^n$ (hence $M$ is spin), without invoking Reeb stability.
5. **Radial-ODE parallel frame and Minkowski embedding (Section 6):** Apply [HZ25, Theorem 4.1(1),(4)] to obtain flatness of the level sets of $u$, then build the parallel orthonormal frame, flat-slice coordinates $(y, u)$, and pp-wave profile $F$ by radial integration from infinity (bypassing the $-(n-3)$ indicial-weight issue in [HZ25, Lemma 6.3] and handling the unit-ball Hölder norm). Show $\partial_a\partial_b F = -2 N^{-2} A_{\hat{n} a b}$ and $\Delta_y F = -2 N^{-2}\mu \le 0$; when $q > n - 3 - \alpha$, the slice mass $m(u) \in L^1(\mathbb{R})$ is constant a.e., forcing $\mu \equiv 0$, $F \equiv 1$, and a proper $C^{3,\alpha}_{\mathrm{loc}}$ embedding into $\mathbb{R}^{1,n}$.
6. **Cartesian sharpness check (Section 7):** Verify the borderline pp-wave slice (cf. [HZ25, Example 8.1]) in global Cartesian coordinates $\tilde{y} = y + \nabla_y L(u, y)$, $\tilde{u} = u$, and compute $E = -P_{\tilde{u}} > 0$, $P_{\tilde{b}} = 0$ on cylinders.

## Files

- `proof.md` — Complete proof of Theorems 1.1 and 1.2, remarks, and full references.
- `verify.py` — Standalone offline companion script (Python 3 standard library `fractions` and `sys` only; exact rational arithmetic over $\mathbb{Q}$, no floating-point arithmetic, 4,104 `require()` checks). It verifies algebraic, tensor, 2-jet/3-jet differential, exponent, ADM cylinder-flux, and counterexample identities; it is not a formalization of the analytic PDE or topological arguments.
- `check_output.txt` — Output of `verify.py` (verified byte-identical across 6 clean-directory runs).
- `log.md` — Chronological UTC work log (prior-art searches, proof development, abandoned routes, tools, and verification).
- `issue_draft.md` — Draft solution issue body for OpenRSI-Foundation/physics-commons.
- `README.md` — This file.

## Reproduction

There is no official checking program for PC-14124 (`verification: expert`). To reproduce `check_output.txt` (tested with Python 3.13.18; no third-party packages required):

```bash
python3 -W error -I -B verify.py
```

The script also produces byte-identical output under `-W error -I -B -O` and `-W error -B -s -P -O` with `PYTHONHASHSEED=11` and `PYTHONHASHSEED=22`. Exploratory symbolic checks during development additionally used SymPy 1.14.0; see `log.md`.

## Sources Used

See Section 8 of `proof.md` for full bibliographic details, Crossref update checks (0 updates on all 7 journal DOIs as of 2026-12-24), and exact version/access disclosures:

- [EHLS16] https://doi.org/10.4171/jems/584 and https://arxiv.org/abs/1110.2087 (v2)
- [HL20] https://doi.org/10.1007/s00220-019-03619-w and https://arxiv.org/abs/1706.03732 (v3)
- [LLU22] https://doi.org/10.1007/s00220-022-04439-1 and https://arxiv.org/abs/2112.12017 (v2)
- [HL24] https://doi.org/10.4310/jdg/1712344222 and https://arxiv.org/abs/2007.00593 (v2)
- [Hua25] https://doi.org/10.5802/crmeca.270
- [HL25] https://doi.org/10.1007/s00526-025-02947-1 and https://arxiv.org/abs/2302.06040 (v2)
- [HZ25] https://doi.org/10.4171/jems/1741 and https://arxiv.org/abs/2403.15984 (v2)
- [HH25] https://arxiv.org/abs/2510.10306 (v1, unrefereed, no journal DOI; context and Remark 4.3 only)
- [HKLZ26] https://arxiv.org/abs/2604.24746 (v2, unrefereed, no journal DOI; context only)
- [BW26] https://arxiv.org/abs/2604.18561 (v2, unrefereed, no journal DOI; abstract page only, context only)
