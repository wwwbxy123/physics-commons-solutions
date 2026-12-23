# PC-2448: Connectedness of the Moduli Space of Asymptotically Flat Static Vacuum Einstein Exterior Metrics

Problem page: https://openrsi.foundation/openrsi-physics/#commons/p/PC-2448 (ID: `PC-002448`, verification: `expert`, no official checking program).

## Result

We prove (`proof.md`, Theorem 1.2) that for every integer $m \ge 4$, every $\alpha \in (0, 1)$, and every decay rate $\delta \in (1/2, 1)$, the full moduli space $E_{\mathrm{full}}$ of $C^{m,\alpha}_\delta$ asymptotically flat static vacuum Einstein exterior solutions $(g, u)$ on $M \cong \mathbb{R}^3 \setminus \mathrm{int}\, B^3(1)$ with $u > 0$, $u \to 1$ at infinity, and strictly positive outward mean curvature $H > 0$ along $\partial M \cong S^2$ is **path-connected** (and hence connected). There is no connected component disjoint from the component containing the flat Euclidean exterior $(g_{\mathrm{Eucl}}, 1)$.

In fact, the pre-quotient space $\mathbb{E}_{\mathrm{full}}$ is path-connected in the $C^{m,\alpha}_\delta$ topology, so the result holds for any quotient by a group of asymptotically flat diffeomorphisms acting on $\mathbb{E}_{\mathrm{full}}$ (including $\mathrm{Diff}_1^{m+1,\alpha}(M)$ with $r^{-\delta}$ or $r^{1-\delta}$ decay, its identity component, or the extension by asymptotic Euclidean motions). The connecting path also remains in the little-Hölder space $c^{m,\alpha}_\delta$ whenever the initial pair does.

## Method

1. **Smoothing (`proof.md`, Section 4):** Connect any $(\tilde g, \tilde u) \in \mathbb{E}_{\mathrm{full}}$ via a Lipschitz path in $\mathbb{E}_{\mathrm{full}}$ to a smooth solution $(g_1, u_1) \in C^\infty_{\delta''}$ ($\delta'' = (1+\delta)/2$) by solving a Bianchi-gauged homotopy in the weaker space $C^{3,\alpha/2}_{\delta'}$ ($\delta' = (\delta + 1/2)/2$) and bootstrapping via a quasilinear Schauder argument, keeping $H > 0$.
2. **Radial pushout and rescaling (`proof.md`, Section 5.1):** Define $g_R = R^{-2}\Phi_R^* g_1$, $u_R = u_1(Rx)$ for $\Phi_R(x) = Rx$. For $R \ge R_{\max}$, $H_{g_R} \ge 1$ and $(g_R, u_R) \to (g_{\mathrm{Eucl}}, 1)$ in $C^{m,\alpha}_\delta$ at rate $O(R^{-\delta})$ as $R \to \infty$.
3. **Two-phase elliptic WKB boundary layer (`proof.md`, Section 5.2):** Along the compact segment $R \in [1, R_{\max}]$ (pulled back to a fixed conformal-Fermi collar), construct a high-frequency two-phase 4D static-vacuum boundary layer of wavelength $k^{-1}$ and amplitude $s \Lambda^{1/2} k^{-1/2}$ ($s \in [0, 1]$), decaying exponentially as $e^{-c k z}$ into $M$, to order $J = 2(N + m' + 10)$ in $\sigma = k^{-1/2}$. Restricting to an inward-shifted oscillatory graph $\Sigma_{\mathrm{app}}$ at depth $O(k^{-3/2})$ cancels the $O(k^{1/2})$ and oscillatory $O(1)$ mean-curvature terms and produces a positive boost $+\frac{1}{2} s^2 \Lambda u_0 (a_1^2 \tilde\omega_1 + a_2^2 \tilde\omega_2)$ in $H_g$.
4. **Two-scale right inverse and six-mode elimination (`proof.md`, Sections 2, 3, 6, 7):** Solve the 4D Lichnerowicz operator with a strictly triangular Bianchi boundary condition (using direct coercivity on a thin slab of width $r_k = k^{-2/3}$, a bulk right inverse supported by a self-contained $C^{4,\alpha}$ 3D Riccati/Carleman unique continuation lemma, and a linear WKB corrector whose linearized Bianchi identity kills the $O(1)$ effective Robin term because the tangential boundary metric is left free). Close the nonlinear problem by Banach contraction, eliminate the six-dimensional asymptotic Euclidean Killing cokernel via the 4D Abbott–Deser superpotential, pull back to $\Sigma_{\mathrm{app}}$, and concatenate the five path segments.

## Files

- `proof.md` — Complete proof of Theorem 1.2, scope of symbolic verification, and references.
- `verify.py` — Standalone offline exact symbolic and rational verification script (Python stdlib `__future__`, `fractions`, `sys`, plus `sympy`; no user-level floating-point literals or arithmetic, no `assert` statements).
- `check_output.txt` — Exact output of `verify.py` (3,046 exact checks passed; byte-identical under `-W error -I -B` and `-W error -I -B -O`).
- `log.md` — Chronological research, prior-art, and verification log with UTC timestamps.
- `issue_draft.md` — Draft Physics Commons solution issue (with placeholders for submitter-supplied fields and unchecked consent boxes).

## Reproduction

PC-2448 has no official checking program (`verification: expert`). To reproduce `check_output.txt` in a clean directory (tested with Python 3.13.18 and SymPy 1.14.0; runtime roughly 2.5–4 minutes on one CPU core):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py
```

And with optimization enabled (confirming byte-identical output):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B -O verify.py
```

`verify.py` verifies the exact algebraic, differential-geometric, truncated WKB (two-phase to $O(\sigma^2)$ and single-phase to $O(\sigma^6)$), linear WKB, and rational exponent/parameter identities; the infinite-dimensional analytic PDE proof resides in `proof.md`.

## Primary Sources

- M. T. Anderson, *The Bartnik quasi-local mass conjectures*, Beijing J. Pure Appl. Math. 1 (2024), no. 2, 405–454. https://arxiv.org/abs/2308.01202 ; https://doi.org/10.4310/bpam.2024.v1.n2.a1
- M. T. Anderson and M. A. Khuri, *On the Bartnik extension problem for the static vacuum Einstein equations*, Class. Quantum Grav. 30 (2013), no. 12, 125005. https://arxiv.org/abs/0909.4550 ; https://doi.org/10.1088/0264-9381/30/12/125005
- Z. An and L.-H. Huang, *Static Vacuum Extensions With Prescribed Bartnik Boundary Data Near a General Static Vacuum Metric*, Ann. PDE 10 (2024), no. 1, article 6. https://arxiv.org/abs/2206.00079 ; https://doi.org/10.1007/s40818-024-00169-w

See `proof.md` (References) for the full list including standard classical background references [4]–[10].
