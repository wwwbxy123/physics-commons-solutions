# PC-90723 (Partial Result): Strict Improvement of Gaussian Domination, Canting Susceptibility Lower Bound, and Rotor Tower Upper Bound

Partial result for [PC-90723](https://github.com/OpenRSI-Foundation/physics-commons/issues/5715) (2D spin-$1/2$ antiferromagnetic Heisenberg model $H_L = \sum_{\{x,y\} \in E(\Lambda_L)} \mathbf{S}_x \cdot \mathbf{S}_y$ on the periodic square lattice $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^2$, even $L \ge 4$).

**This is a partial result.** It does **not** resolve the main Task, Milestone 1 (exact Casimir ratios $S(S+1)/2$), or Milestone 2 (existence of the limit defining $\chi_\perp$).

## Results

1. **Theorem 1 & Corollary 1.1 (unconditional):** Strict quantitative improvement of the zero-temperature Dyson–Lieb–Simon (DLS) Gaussian-domination bound for **all** $h \in \mathbb{R}$ and **all** even $L \ge 4$:
   $$\min \operatorname{spec}(H_L - h S_{\mathrm{tot}}^z) \ge E_0(L) - \left(\frac{1}{16} - \varepsilon\right) L^2 h^2, \qquad \varepsilon = 10^{-6}$$
   (more sharply, $\varepsilon = 119 \times 10^{-8}$, with certified lower bound $0.000001193994$). Consequently:
   - $\limsup_{h \downarrow 0} \frac{2(e_0(0) - e_0(h))}{h^2} \le \frac{1}{8} - 2 \times 10^{-6} = \frac{62499}{500000} = 0.124998$ (improving $1/8$);
   - $L^2(E_S(L) - E_0(L)) \ge \frac{250000}{62499} S^2 = \left(4 + \frac{4}{62499}\right) S^2$ for all even $L \ge 4$ and all $S \in \{0, 1, \dots, L^2/2\}$, strictly exceeding $(4 + 6.4 \times 10^{-5}) S^2$ for all $S \ge 1$ (improving $4 S^2$).

2. **Theorem 2 (unconditional inequality; conditional positivity):** Let $m^* = \limsup_{L \to \infty,\, L \text{ even}} m_s(L)$. For all $|h| \le 1 + \sqrt{13}$,
   $$e_0(0) - e_0(h) \ge \frac{\sqrt{13} - 1}{12} (m^*)^2 h^2, \qquad \liminf_{h \downarrow 0} \frac{2(e_0(0) - e_0(h))}{h^2} \ge \frac{\sqrt{13} - 1}{6} (m^*)^2,$$
   where $\frac{\sqrt{13}-1}{6} \in (0.4342585459, 0.4342585460)$ improves the baseline constant $1/4$ by a factor $\frac{2(\sqrt{13}-1)}{3} \in (1.7370, 1.7371)$. The same bound holds with $m^*$ replaced by the staggered magnetization $m_{\mathrm{sb}}$ of any state on $\mathbb{Z}^2$ of energy density $e_0(0)$ along a sequence of even boxes. Strict positivity is conditional on $m^* > 0$ (or $m_{\mathrm{sb}} > 0$). (Plugging in unrefereed 2026 LRO preprints whose proofs were not checked gives $> 9.94 \times 10^{-4}$ for Chadha et al.'s $m_x^2 \ge 7.63 \times 10^{-4}$ and $> 3.517 \times 10^{-3}$ for Misaki's $r_N^2 \ge 81/10000$; see Section 7 of `PROOF.md`.)

3. **Theorem 3 (conditional on Néel LRO):** Unconditionally, $-3/4 \le e_0(L) \le -197/338$ for all even $L \ge 4$, so $4|e_0(0)| \ge 394/169 > (1 + \sqrt{13})/2$. Assuming $m_* = \liminf_{L \to \infty,\, L \text{ even}} m_s(L) > 0$, every fixed integer $S \ge 1$ obeys
   $$\limsup_{L \to \infty,\, L \text{ even}} L^2\bigl(E_S(L) - E_0(L)\bigr) \le \frac{1}{m_*^2}\left[4|e_0(0)| + \frac{1 + \sqrt{13}}{4}\bigl(S(S+1) - 2\bigr)\right],$$
   which is strictly smaller than $\frac{2|e_0(0)|}{m_*^2} S(S+1)$ for all $S \ge 2$ (and sharpens Tasaki's leading $S^2$ coefficient $324/m_*^2$ for fixed $S$). Under the additional radial-concentration hypothesis $\lim_{L \to \infty} \langle \Phi_0, (\mathbf{n}_L^2 - m^2)^2 \Phi_0 \rangle = 0$ with $m > 0$,
   $$\limsup_{L \to \infty,\, L \text{ even}} L^2\bigl(E_S(L) - E_0(L)\bigr) \le \frac{1 + \sqrt{13}}{4 m^2} S(S+1)$$
   for every fixed $S \ge 1$, strictly improving $\frac{4|e_0(0)|}{m^2}$ even at $S = 1$.

## Method

- **Theorem 1:** Represents the imaginary-time slab of width $\delta = 1/4000$ as a discrete $N$-bin bipartite tensor network on $(\mathbb{C}^4)^{\otimes N}$ with symmetrized single-site spin tensors. Reflection positivity across bond-bisecting planes bounds $\|K_N(\mathbf{U})\| \le \|K_N(\mathbf{I})\|$ for arbitrary link contractions $U_e$. Perturbing the standard Weyl link rotation $W_N$ (field $b = (1-\alpha)h$) by $U_N(t) = e^{t(G_{2,N} + G_{3,N})} W_N$ ($t = \alpha h$, $\alpha = 1/50000$) generates the additional Zeeman term $\delta t S_{\mathrm{tot}}^z$ from the equal-time commutator of $G_{2,N}$ at zero first-order vacuum cost, while $G_{3,N}$ cancels the resulting $O(\delta^2)$ two-site commutator term identically on every subset $X \subset \Lambda_L$. A non-commutative operator polymer expansion—controlled via a Stinespring/Cauchy–Schwarz site-tensor bound, polydisc Cauchy–Möbius estimates ($R = 27$), exact fixed polyomino counts $A_1, \dots, A_{10}$ with a $\frac{3}{4}(27/4)^m$ $3$-ary tree tail, and a ratio induction—bounds the slab remainder before taking $N \to \infty$ at fixed $L, h$. Fields $|h| > 5$ follow from $h = 4$ and $\|S_{\mathrm{tot}}^z\| \le L^2/2$.
- **Theorems 2 and 3:** Bounds the canting/tangential energy cost via the $5$-site star operator $W_i(\mathbf{u}) = -\mathbf{S}_i \cdot \mathbf{J}_i - (\mathbf{u} \cdot \mathbf{S}_i)(\mathbf{u} \cdot \mathbf{J}_i) \in [-2, (1+\sqrt{13})/2]$. Theorem 2 applies staggered $y$-rotations to a $U_x(\pi/2)$-symmetric state built from $n_1^p(1 + n_1/\sqrt{\rho}) \Phi_0$ (or to the four-fold $x$-rotation average of an infinite-volume state). Theorem 3 evaluates symmetrized trial states $\frac{1}{2}(n_+^S p(\mathbf{n}_L^2) + p(\mathbf{n}_L^2) n_+^S) \Phi_0$ in the $\mathbf{S}_{\mathrm{tot}}^2 = S(S+1)$ sector by exact double-commutator reduction, $\mathrm{SO}(3)$ averaging, a spin-$K$ coherent-state (Berezin–Lieb) identity on $\mathbf{S}_{A \setminus \{x\}}$, and polynomial/$C^1$ approximation of a regularized radial profile $f_\epsilon(u) = (u + \epsilon^2)^{-(S-1)/2}$.

## Files and reproduction

- `PROOF.md` — Complete self-contained proofs of Theorems 1–3, Corollary 1.1, and all lemmas, with section "Relation to Earlier Work".
- `verify.py` — Standalone exact integer/rational verification script (Python 3 standard library only: `fractions`, `math`, `sys`; no floats, no complex literals, no `assert`).
- `check_output.txt` — Exact stdout captured from running `verify.py` on the final files, ending in `VERIFIED`.
- `README.md` — This summary.
- `log.md` — Dated UTC work log, including dead ends and refinements.

To reproduce (tested with Python 3.13.18; single thread, ~2–4 s wall time, ~85 MB peak RSS; byte-identical output with and without `-O`):

```bash
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W error -I -B -O verify.py
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W error -I -B verify.py
```

## Sources

Only directly opened sources are listed (tracker checked 2026-12-24 UTC: issue #5715 is open with 2 intake comments, and repository-wide searches returned no competing solution issues or pull requests for PC-90723):

1. PC-90723 problem statement, https://github.com/OpenRSI-Foundation/physics-commons/issues/5715 (also source of cited baseline Lieb–Mattis and DLS statements).
2. H. Tasaki, *J. Stat. Phys.* **174**, 735–761 (2019), arXiv:1807.05847v6 (https://arxiv.org/abs/1807.05847) — read abstract, Sections 3.1–3.3, Section 4.4.
3. N. Chadha, T. Wang, P. A. Nosov, M. G. Scheer, and E. Khalaf, unrefereed preprint arXiv:2611.03241v1 (https://arxiv.org/abs/2611.03241) — read pp. 1–2 and Eqs. (25)–(26) (p. 6); proofs not checked; cited only in a conditional remark.
4. A. W. Sandvik, *J. Stat. Mech.* (2026) 043101, doi:10.1088/1742-5468/ae4f80, arXiv:2601.20189 (https://arxiv.org/abs/2601.20189) — read abstract page only.
5. K. Misaki, unrefereed preprint hexagon:2612.06186v1 (https://hexagonmath.org/abs/2612.06186v1) — read abstract page only; proofs not checked; cited only in a conditional remark.

*Prepared with an AI agent.*
