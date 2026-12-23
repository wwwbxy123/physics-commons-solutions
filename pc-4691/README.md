# PC-4691: $C^1$-Generic Coincidence of Milnor, Statistical, and Minimal Attractors for Surface Diffeomorphisms

- **Problem:** Physics Commons PC-4691 (PC-004691) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-4691
- **Claim:** `partial result`
- **Official checker:** None (`verification: expert`)

## Result

For every closed smooth surface $M$ ($\dim M = 2$, compact, without boundary, nonempty, possibly disconnected and possibly non-orientable), there exists a residual subset $\mathcal{R} \subset \mathrm{Diff}^1(M)$, independent of the choice of normalized smooth volume $m$, such that for every $f \in \mathcal{R}$ and every normalized smooth volume $m$ on $M$,

$$A_{\min}(f) = A_{\mathrm{stat}}(f) = A_M(f) = \overline{\mathcal{A}_{\mathrm{hyp}}(f)},$$

where $\mathcal{A}_{\mathrm{hyp}}(f)$ is the union of all transitive hyperbolic attractors of $f$ (including all hyperbolic periodic sinks), and every weak-$*$ subsequential limit of $\mu_N = \frac{1}{N}\sum_{k=0}^{N-1} f_*^k m$ has support equal to $\overline{\mathcal{A}_{\mathrm{hyp}}(f)}$ (Theorem 1.1). This holds unconditionally, including when $f$ has infinitely many sinks (without assuming $C^1$-density of Axiom A on surfaces or that sink basins have full measure).

Supporting results proved in `proof.md`:

- **Theorem 1.2 (all $d \ge 2$):** A weighted $C^1$ closing lemma for the Jacobian. If $\limsup_{n\to\infty} \frac{1}{n}\log J_{f^n}(y) \le c$ and $p \in \omega(y)$ is non-periodic, then arbitrarily $C^1$-close to $f$ (modifying $f$ only on a compact subset of a given open neighborhood $U \supseteq \omega(y)$) there is a diffeomorphism $g$ with a hyperbolic periodic orbit $O \subset U$ meeting a given open neighborhood $B \ni p$ and satisfying $\frac{1}{\#O}\log|\det Dg^{\#O}(z)| < c + \delta$.
- **Proposition 3.3 (all $d \ge 2$):** $\overline{\mathcal{A}_{\mathrm{hyp}}(f)} \subseteq A_{\min}(f)$ on a residual subset $\mathcal{R}_1 \subset \mathrm{Diff}^1(M)$.
- **Corollary 1.3 ($d = 2$):** For $f \in \mathcal{R}$ and $m$-a.e. $y \in M$, either $\omega(y) \subseteq \overline{\mathrm{Sink}(f)}$ or $y$ lies in the basin of a nontrivial transitive hyperbolic attractor; if $\mathrm{Sink}(f)$ is finite, $f$ has only finitely many transitive hyperbolic attractors and their basins cover full $m$-measure.

**What remains open:** The regimes $(\dim M \ge 3, r = 1)$ and $(\dim M \ge 2, r \ge 2)$ are not settled here.

## Method

1. **Lower inclusion (Section 3.1):** Sinks enter $A_{\min}(f)$ directly. For saddle-type transitive hyperbolic attractors, upper semicontinuity of $\mathcal{E}(f, \Lambda_f) = \{\mu : h_\mu(f) \ge \int \log J^u_f\,d\mu\}$, a self-contained $C^2$ full-support proof following Ledrappier (Lemma 3.2), and Crovisier–Yang–Zhang (Theorem C) give $\overline{\mathcal{A}_{\mathrm{hyp}}(f)} \subseteq A_{\min}(f)$ on a residual set $\mathcal{R}_1$.
2. **Non-attracting basic sets (Section 3.2):** A self-contained 2D geodesic-curvature and bounded-distortion argument shows that $C^2$ non-attracting saddle-type hyperbolic basic sets have zero-volume stable sets (Lemma 3.4); outer regularity extends this to a residual set $\mathcal{R}_2 \subset \mathrm{Diff}^1(M)$.
3. **Weighted $C^1$ closing lemma (Section 4):** Combining Bonatti–Crovisier's perturbative-cube step sequences (Proposition A.3) with an explicit Whitney tiling of $(-1, 1)^d$ (Lemma 4.2), a static ball-clustering partition at each perturbation level (Lemma 4.3), and two negative-weight simple-cycle extractions (Lemma 4.4) yields Theorem 1.2 and a residual set $\mathcal{R}_{\mathrm{per}}$.
4. **Domination and hyperbolicity away from sinks (Sections 5–6):** For an open set $V$ robustly free of sinks, a self-contained 2D perturbation argument using Franks' lemma gives uniform $L_*$-domination of all nearly dissipative periodic orbits meeting $V$ (Proposition 5.1). Using Pujals–Sambarino (2000, 2009) and a self-contained Lipschitz graph transform for normally contracting $C^1$ circles (Lemma 6.1, handling both orientable and twisted normal bundles), every dominated chain-transitive set is uniformly hyperbolic on a residual set $\mathcal{R}_3$ (Proposition 6.2).
5. **Assembly (Section 7):** By Borel–Cantelli, $\limsup \frac{1}{n}\log J_{f^n}(y) \le 0$ for $m$-a.e. $y$ (Lemma 2.2). If $\omega(y)$ exits $\overline{\mathrm{Sink}(f)}$ at a point in $V$, Theorem 1.2 and $\mathcal{R}_3$ link $\omega(y)$ to a nearly dissipative saddle $q \in V$. By Bonatti–Crovisier, $C(q) = H(q, f)$; shadowing transverse homoclinic orbits with long loops around $O(q)$ gives $L_*$-domination and hence hyperbolicity and local maximality of $C(q)$. Either $W^u(C(q)) = C(q)$ (making $C(q)$ a transitive hyperbolic attractor) or $W^u(C(q)) \ne C(q)$ (excluded on a full-measure set by $\mathcal{R}_2$).

## Files

- `proof.md` — Complete proof, scope discussion, and full bibliography (17 references, with access disclosures).
- `verify.py` — Standalone offline exact-arithmetic verification script (Python 3.10+ standard library only: `__future__`, `fractions`, `itertools`, `sys`; zero floating-point values, zero `assert` statements).
- `check_output.txt` — Exact stdout of `verify.py` (`ALL 57117 EXACT CHECKS PASSED.`), byte-identical under `-W error -I -B` and `-W error -I -B -O`.
- `log.md` — Chronological work log (UTC timestamps) covering prior-art checks, rejected approaches, proof development, and verification runs.
- `issue_draft.md` — Draft solution issue for `OpenRSI-Foundation/physics-commons`.

## Reproduction

Run from a directory containing `verify.py` (tested with Python 3.13.18; no external packages or network access required):

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
```

Both commands produce output byte-identical to `check_output.txt` (57,117 exact checks, exit code 0, empty stderr). Note that `verify.py` verifies the explicit algebraic identities, numerical constants, matrix/norm inequalities, and combinatorial algorithms of `proof.md`; it is not a formalization of the full analytic and topological proof.

## Primary Sources Used in the Proof

- C. Bonatti and S. Crovisier, *Invent. Math.* 158 (2004), 33–104, https://doi.org/10.1007/s00222-004-0368-1 (arXiv:math/0306383v1 opened: https://arxiv.org/abs/math/0306383 )
- S. Crovisier, D. Yang, and J. Zhang, *Comm. Math. Phys.* 375 (2020), 725–764, https://doi.org/10.1007/s00220-019-03668-1 (arXiv:1811.12472v2 opened: https://arxiv.org/abs/1811.12472 )
- E. R. Pujals and M. Sambarino, *Ann. of Math.* 151 (2000), 961–1023, https://doi.org/10.2307/121127 (published PDF via arXiv:math/0005303v1 opened: https://arxiv.org/abs/math/0005303 )
- E. R. Pujals and M. Sambarino, *Ann. of Math.* 169 (2009), 675–740, https://doi.org/10.4007/annals.2009.169.675 (published PDF opened)
- F. Ledrappier, *Publ. Math. IHÉS* 59 (1984), 163–188, https://doi.org/10.1007/bf02698772 (published PDF opened via Numdam: http://www.numdam.org/item/PMIHES_1984__59__163_0.pdf ; attribution for self-contained Lemma 3.2)

See `proof.md` for all 17 references, including problem sources (https://doi.org/10.1088/0951-7715/21/7/t01 and https://doi.org/10.4213/rm10227e ), context references, and exact access disclosures.
