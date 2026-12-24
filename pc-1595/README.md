# PC-1595: Finiteness of Hutchings' first elementary symplectic capacity for four-dimensional Liouville domains

- **Problem:** PC-1595 (PC-001595) — https://openrsi.foundation/openrsi-physics/#commons/p/PC-1595
- **Claim:** `full solution` (answers the question in the negative)
- **Verification mode:** expert (no official checking program for this problem)

## Result

Hutchings' first elementary symplectic capacity $c_1$ (also denoted $c_1^{\mathrm{Alt}}$) is **not** finite for every compact four-dimensional Liouville domain.

Let $E = \mathbb{R}^2/\mathbb{Z}^2$, $T^4 = E \times E$ with standard symplectic form $\omega_0 = dx_1 \wedge dy_1 + dx_2 \wedge dy_2$, and $D = (E \times \{0\}) \cup (\{0\} \times E)$. In `proof.md` we prove:

- **Proposition 1:** For any compact symplectic four-manifold $(X', \omega')$ admitting a smooth symplectic embedding $(T^4 \setminus D, c\,\omega_0) \hookrightarrow (\mathrm{int}(X'), \omega')$ with $c > 0$, we have $\widehat{c}_k(X', \omega') = +\infty$ for all $k \ge 1$. If $(X', \omega')$ is closed, or is a nondegenerate compact four-dimensional Liouville domain, then $c_k(X', \omega') = c_k^{\mathrm{tame}}(X', \omega') = +\infty$ for all $k \ge 1$ (already with distinct point constraints in $\mathrm{int}(X')$).
- **Theorem 1:** An explicit smoothed product $(X, \lambda)$ of two once-punctured tori inside $(T^4 \setminus D, \omega_0)$ is a compact connected Liouville domain with smooth connected boundary $Y = \partial X$ whose interior contains a symplectic copy of $(T^4 \setminus D, \frac{1}{2}\omega_0)$ via backward Liouville flow. Consequently, there exists a compact connected nondegenerate collar-graph perturbation $(X_f, \lambda_f) \subset \mathrm{int}(X)$ with connected boundary satisfying $\widehat{c}_k(X_f, d\lambda_f) = c_k(X_f, \lambda_f) = c_k^{\mathrm{tame}}(X_f, d\lambda_f) = +\infty$ for all $k \ge 1$. The same equalities hold for $(X, \lambda)$ itself, both under Hutchings' supremum definition and as the limit along any sequence of nondegenerate collar-graph approximations with $f_n \to 0$ in $C^0(Y)$.
- **Corollary 1:** $\widehat{c}_k(T^4, \omega_0) = c_k(T^4, \omega_0) = c_k^{\mathrm{tame}}(T^4, \omega_0) = +\infty$ for all $k \ge 1$ on the standard integral four-torus (which contains no Zehnder torus hypersurface).
- **Corollary 2:** $c_k^{\mathrm{ECH}} = +\infty$ for all $k \ge 1$ on $(X_f, \lambda_f)$ and $(X, \lambda)$ (via Hutchings' inequality $c_k \le c_k^{\mathrm{ECH}}$).

## Method

Given an arbitrary energy bound $L \ge 1$, we perturb $\omega_0$ by a small exact $2$-form $\varepsilon d\tilde\beta$ on $T^4$ whose wedge-product components against the two closed integral self-dual $2$-forms $\alpha_1, \alpha_2$ are prescribed smooth mean-zero functions $h_1, h_2$ supported away from $D$, with $\tilde\beta$ vanishing near $(0, 0)$ via a two-step Cauchy–Pompeiu solution of $\bar\partial$. An explicit $4 \times 4$ matrix formula yields an $\omega_\varepsilon$-compatible almost complex structure $J_\varepsilon$ that equals $J_0$ identically on $\nu_{1/10}(D)$ and satisfies $v^*\alpha_i = (\varepsilon h_i / \rho_\varepsilon)\, v^*\omega_\varepsilon$ for every $J_\varepsilon$-holomorphic map $v$. A two-step relative Moser isotopy carries $\omega_\varepsilon$ back to $\omega_0$ while preserving $D$.

A compactness-free logarithmic cutoff and pigeonhole argument over $K$ disjoint shells near $D$, paired with Brouwer degree for compactly supported integral representatives of $\alpha_1, \alpha_2$, shows that for tiny $\delta > 0$ any proper $J_\varepsilon$-holomorphic map $v : S \to T^4 \setminus \overline{\nu_\delta(D)}$ of area at most $L$ has $|\int_S (h_i/\rho_\varepsilon)\, v^*\omega_\varepsilon| < \eta_0$ for $i = 1, 2$. An asymmetric two-ball moat configuration for $(h_1, h_2)$ together with a self-contained monotonicity lemma then yields a contradiction for any such curve through a fixed point $x$, using the scaling gap between four-dimensional volume ($r_2^4$) and two-dimensional monotonicity area ($r_2^2$).

The proof uses no Seiberg–Witten theory, ECH, SFT, Gromov–Taubes or Bishop compactness, or geometric measure theory, and invokes no theorem from any unrefereed preprint. The sole external theorem used in Theorem 1 is $C^\infty$-generic nondegeneracy of contact forms (Albers–Bramham–Wendl, Appendix A, Theorem 13 in arXiv:0901.0854v3); Corollary 2 additionally cites Theorem 6.1 of arXiv:2201.03143v3.

## Files

- `proof.md` — complete, self-contained proof, scope remarks, and references.
- `verify.py` — standalone offline exact verification script for the algebraic, matrix, differential-form, geometric, and rational inequality steps in `proof.md`.
- `check_output.txt` — exact stdout of `verify.py` (1119 exact checks, byte-identical across all four replay modes below).
- `log.md` — UTC-timestamped work log, including prior-art checks, discarded approaches, and verification runs.
- `issue_draft.md` — draft submission issue for `OpenRSI-Foundation/physics-commons` (with submission metadata fields left to be filled in before posting).

## Scope of `verify.py` and reproduction

`verify.py` verifies the symbolic identities, signs, matrix algebra, differential-form computations, torus geometry, rational constant bounds (including a Dalzell-integral bracket $1979/630 < \pi < 22/7$), sample parameter instantiations ($L = 1, 10, 1000$), and consistency/contrast checks used in `proof.md`. It is **not** a formal proof-assistant proof of the full analytic theorem; the analytic proof lives in `proof.md`. All checks in `verify.py` use Python `int`, `fractions.Fraction`, and exact SymPy symbolic operations with no user-level floating-point literals, no `float()` calls, no `evalf()` calls, and no `assert` statements (SymPy itself is treated as an external symbolic library).

Requires Python 3 (tested with Python 3.13.18) and SymPy (tested with SymPy 1.14.0), with no network access. From a directory containing `verify.py`, run:

```bash
python3 -W error -I -B verify.py
python3 -W error -I -B -O verify.py
PYTHONHASHSEED=11 python3 -W error -B -s -P -O verify.py
PYTHONHASHSEED=22 python3 -W error -B -s -P -O verify.py
```

Each invocation prints the exact contents of `check_output.txt` and exits with status 0.

## Sources used

For the two published papers below, only the arXiv v3 LaTeX sources were inspected (not the publisher PDFs); Crossref `filter=updates:` returned 0 updates for both DOIs on 2026-12-24. The four 2025–2026 arXiv preprints are cited only for context (and the definition of $c_k^{\mathrm{tame}}$, restated in `proof.md`).

- P. Albers, B. Bramham, C. Wendl, *On nonseparating contact hypersurfaces in symplectic 4-manifolds*, Algebr. Geom. Topol. 10 (2010), no. 2, 697–737, DOI 10.2140/agt.2010.10.697 — https://arxiv.org/abs/0901.0854v3
- M. Hutchings, *An elementary alternative to ECH capacities*, PNAS 119 (2022), no. 35, e2203090119, DOI 10.1073/pnas.2203090119 — https://arxiv.org/abs/2201.03143v3
- K. Irie, *Strong closing lemmas in Hamiltonian dynamics*, arXiv:2512.05523v1 — https://arxiv.org/abs/2512.05523
- M. Hutchings, *Elementary spectral invariants and three-dimensional Reeb dynamics*, arXiv:2605.12958v1 — https://arxiv.org/abs/2605.12958
- G. Beiner, *Infinite ECH Capacities and Anosov Flows*, arXiv:2606.28316v2 — https://arxiv.org/abs/2606.28316v2
- G. Beiner, *The ECH and alternative ECH capacities of closed symplectic 4-manifolds*, arXiv:2608.19042v2 — https://arxiv.org/abs/2608.19042v2
