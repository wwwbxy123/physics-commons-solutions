# PC-7166: Rigidity of a centrally symmetric outer billiard integrable on one side of a four-periodic curve

- **Problem:** PC-7166 (`PC-007166`), https://openrsi.foundation/openrsi-physics/#commons/p/PC-7166
- **Claim:** `full solution` (both parts (a) and (b) answered in the affirmative; no official checking program, expert verification)

## Result

Let $\gamma \subset \mathbb{R}^2$ be a $C^2$ simple closed curve of strictly positive curvature bounding a centrally symmetric compact convex domain $K$, and let $T : \mathbb{R}^2 \setminus K \to \mathbb{R}^2 \setminus K$ be the outer billiard map defined using either consistent choice of supporting line. Suppose $T$ admits a continuous rotational $T$-invariant curve $\alpha$ (a continuous simple closed $T$-invariant curve in $\mathbb{R}^2 \setminus K$ whose bounded complementary component contains $K$) consisting of orbits of period four. In `proof.md` (Theorem 1.1), we prove:

- **(a)** If the bounded inner annulus $A_{\mathrm{in}}$ between $\gamma$ and $\alpha$ is foliated by (or merely covered by) continuous rotational $T$-invariant curves, then $\gamma$ is an ellipse (including circles).
- **(b)** If the unbounded outer region $A_{\mathrm{out}}$ outside $\alpha$ is foliated by (or merely covered by) continuous rotational $T$-invariant curves, then $\gamma$ is an ellipse (including circles).

No extra regularity, closeness, or symmetry hypotheses on $\gamma$ are assumed, and no unrefereed preprints or numerical computations are used as proof steps. Corollary 1.3 gives the corresponding one-sided variational rigidity statements for locally minimizing orbits of Bialy's polar generating function $S$ (and shows that for any non-elliptic such curve, both $A_{\mathrm{in}}$ and $A_{\mathrm{out}}$ contain nonempty open sets of orbits with a finite-segment action Hessian that is not positive semidefinite).

## Method

1. **Centroaffine coordinates (Section 2):** Centering $K$ at $0$ and parametrizing $\gamma$ by $s \in \mathbb{R}/L\mathbb{Z}$ ($L = 2\operatorname{Area}(K)$) with $y = x'$, $\omega(x, y) = 1$, $y' = -p x$ ($p \in C^0$, $p > 0$), and $M_0 = x - \tau y$, $M_1 = x + \tau y$, Bialy's generating function is $S(\varphi_0, \varphi_1) = \tau \in C^2$. With weights $A(z) = |z|^{-2}$ and $B = A \circ T_+$, the weighted integrand splits as $\mathcal{F}(M_0)\,p\tau = F_1 + F_{23} \in L^1((0, L) \times (0, \infty))$.
2. **Invariant curves and Radon normalization (Section 3):** Self-contained proofs of Birkhoff's graph property and a calibration inequality show that every continuous rotational invariant curve consists of strictly globally minimizing orbits and that $T_+^2(z) = -z$ on $\alpha$. After a unique positive dilation $z \mapsto \kappa^{-1/2} z$, $K$ satisfies $K^\circ = J K$, $\gamma$ carries a $C^1$ map $\sigma$ with $x(\sigma(s)) = y(s)$, $y(\sigma(s)) = -x(s)$, $\sigma' = p$, and $p \circ \sigma = 1/p$, and $\alpha = \{\tau = 1\}$ separates $A_{\mathrm{in}} = \{0 < \tau < 1\}$ from $A_{\mathrm{out}} = \{\tau > 1\}$.
3. **Weighted Bialy–Hopf inequality on invariant subsets (Section 4):** A finite-step Riccati recursion (from leading principal minors of the tridiagonal action Hessians) combined with a $1$-Lipschitz radial cutoff $\zeta(|z|/R)$ proves $\int_U \mathcal{F}\,d\mu \ge 0$ for every $T_+$-invariant Borel set $U \subseteq \mathcal{M}_2$, bounded or unbounded.
4. **Exact bisection (Section 5, Theorem 1.2):** The substitution $\tilde s = \sigma(s)$ bisects $F_1$ into two integrals each equal to $\frac{\pi}{2}\int_0^L \sqrt{p}\,ds$. For $F_{23}$ (total integral $-2\pi^2$), pairing $s$ with $\sigma(s)$ at $\tau = 1$ yields $\frac{\pi}{2}(p/b + 1/a) + \frac{d}{ds}\Phi(u(s), \theta(s))$, where $u = \frac{1}{2}\ln(|x|^2/|y|^2)$, $\theta = \frac{\pi}{2} - \arctan\langle x, y \rangle$, and $\Phi(u, \theta) = \frac{1}{2}\int_0^u \ln\frac{\cosh v + \cos\theta}{\cosh v - \cos\theta}\,dv \in C^\infty(\mathbb{R} \times (0, \pi))$. Integrating over $[0, L]$ gives $-\pi^2$ on each side, so $I_{\mathrm{in}} = I_{\mathrm{out}} = \frac{\pi}{2}(\int_0^L \sqrt{p}\,ds - 2\pi)$.
5. **Rigidity (Section 6):** Using $\int_0^L p\,ds = L$, AM–GM, and a self-contained proof of the planar symmetric Blaschke–Santaló inequality $\operatorname{Area}(K)\operatorname{Area}(K^\circ) \le \pi^2$ (giving $L \le 2\pi$), we get $I_{\mathrm{in}} = I_{\mathrm{out}} = \frac{\pi}{2}(L - 2\pi) - \frac{\pi}{4}\int_0^L (\sqrt{p} - 1)^2\,ds \le 0$. Thus $I_{\mathrm{in}} \ge 0$ or $I_{\mathrm{out}} \ge 0$ forces $p \equiv 1$, hence $x'' + x = 0$, so $\gamma$ is an ellipse.

## Files

- `README.md` — this overview and reproduction instructions.
- `proof.md` — complete self-contained proof, per-theorem prior-art comparison table, verification summary, and references.
- `verify.py` — standalone offline verification script (91 exact symbolic checks over $\mathbb{Q}$ in SymPy and 98 certified 160-bit ball-arithmetic checks in `python-flint`; independent of the analytic proof).
- `check_output.txt` — exact stdout captured from `verify.py` (2,179 bytes, 189/189 checks passed, 0 bytes stderr).
- `log.md` — UTC-timestamped chronological work log (searches, exploratory computations, errors and fixes, verification runs).
- `issue_draft.md` — draft Physics Commons solution issue (with placeholders for submitter-supplied fields and unchecked consent boxes).

## Reproduction

There is no official checking program for PC-7166. To reproduce `check_output.txt` offline, use a Python environment with Python 3.13.18, SymPy 1.14.0, and `python-flint` 0.9.0 installed (no network access or auxiliary data files are required), and run from the directory containing `verify.py`:

```bash
env -i PATH="$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -I -B verify.py | cmp - check_output.txt
```

To test deterministic behavior across optimization and hash seeds as well:

```bash
for seed in 11 22; do
  env -i PATH="$PATH" PYTHONHASHSEED="$seed" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
    MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
    python3 -W error -B -s -P -O verify.py | cmp - check_output.txt
done
```

Each run completes in roughly 20–35 seconds on a single CPU thread.

## Sources used

1. Misha Bialy, *Integrable outer billiards and rigidity*, Journal of Modern Dynamics 20 (2024), 51–65. https://doi.org/10.3934/jmd.2024002 | https://arxiv.org/abs/2306.12494 (v3).
2. Misha Bialy and Andrey E. Mironov, *Integrable Billiards and Related Topics*, Proceedings of the International Congress of Mathematicians 2026 - Volume 5: Invited Lectures (Sections 9–11) (2026), 42–58. https://doi.org/10.1137/25m1804078 | https://arxiv.org/abs/2510.03790 (v2).
3. Mark Berezovik and Misha Bialy, *Outer billiards of symplectically self-polar convex bodies*, Mathematische Annalen 394(1) (2026), article 5. https://doi.org/10.1007/s00208-026-03400-0 | https://arxiv.org/abs/2501.12165 (v2).
4. Luca Baracco, Olga Bernardi, and Alessandra Nardi, *Bialy-Mironov type rigidity for centrally symmetric symplectic billiards*, Nonlinearity 37(12) (2024), 125025. https://doi.org/10.1088/1361-6544/ad8f25 | https://arxiv.org/abs/2402.19154 (v1).
5. Misha Bialy and Andrey E. Mironov, *The Birkhoff-Poritsky conjecture for centrally-symmetric billiard tables*, Annals of Mathematics 196(1) (2022), 389–413. https://doi.org/10.4007/annals.2022.196.1.2 | https://arxiv.org/abs/2008.03566 (v4).
6. Misha Bialy, Gil Bor, and Serge Tabachnikov, *Self-Bäcklund curves in centroaffine geometry and Lamé's equation*, Communications of the American Mathematical Society 2(6) (2022), 232–282. https://doi.org/10.1090/cams/9 | https://arxiv.org/abs/2010.02719 (v3).
7. Misha Bialy and Daniel Tsodikovich, *Locally maximising orbits for the non-standard generating function of convex billiards and applications*, Nonlinearity 36(3) (2023), 2001–2019. https://doi.org/10.1088/1361-6544/acbb50 | https://arxiv.org/abs/2203.15552 (v2).
